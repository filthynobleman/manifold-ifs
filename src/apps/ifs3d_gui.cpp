/**
 * @file        ifs3d_gui.cpp
 *
 * @brief       Interactive viewer for distance-based IFS on surfaces (Polyscope).
 *
 * @details     Usage: IFS3DGUI [config.json | mesh.obj]
 *
 *              - Shift + left click on the mesh sets the source triangle (automatic
 *                placement) or adds an attractor (manual placement).
 *              - Every parameter of the JSON configuration can be edited, loaded and
 *                saved, so that runs set up here can be reproduced with IFS3D.
 *              - Geodesic maps are computed in a background thread and cached per
 *                triangle; the simulation advances a few steps per frame.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include <ifs/3d/config3d.hpp>
#include <ifs/3d/geodesics.hpp>
#include <ifs/3d/ifs3d.hpp>
#include <ifs/3d/mesh.hpp>
#include <ifs/3d/pointcloud.hpp>
#include <ifs/3d/simulation3d.hpp>
#include <ifs/utils/baker.hpp>
#include <ifs/utils/utils.hpp>

#include <polyscope/pick.h>
#include <polyscope/point_cloud.h>
#include <polyscope/polyscope.h>
#include <polyscope/surface_mesh.h>

#include <imgui.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <future>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace fs = std::filesystem;


namespace
{

using Clock = std::chrono::steady_clock;

double SecondsSince(Clock::time_point t)
{
    return std::chrono::duration<double>(Clock::now() - t).count();
}

// Fixed-size text buffer for ImGui text fields
struct TextField
{
    char Buf[1024] = { 0 };
    void Set(const std::string& s)
    {
        std::snprintf(Buf, sizeof(Buf), "%s", s.c_str());
    }
    std::string Get() const { return std::string(Buf); }
};

bool EndsWithIgnoreCase(const std::string& s, const std::string& Suffix)
{
    if (s.size() < Suffix.size())
        return false;
    for (size_t i = 0; i < Suffix.size(); ++i)
        if (std::tolower((unsigned char)s[s.size() - Suffix.size() + i]) != std::tolower((unsigned char)Suffix[i]))
            return false;
    return true;
}

const char* SimTypeNames[] = { "regular", "no_duplicate", "avoid_neighbor", "avoid_opposite" };
const char* MethodNames[] = { "exact", "heat", "fmm (fast marching)" };


// Result of a background computation of geodesic maps
struct MapJobResult
{
    std::shared_ptr<const ifs::GeodesicSolver> Solver;
    std::vector<int> Tris;
    std::vector<std::shared_ptr<const ifs::ExpMapUV>> Maps;
    std::string Error;
    double Seconds = 0.0;
};


class App
{
public:
    enum class Mode { AUTOMATIC = 0, MANUAL = 1 };
    enum class JobPurpose { SOURCE_PREVIEW, RUN };
    enum class RunState { IDLE, RUNNING, PAUSED, FINISHED };

private:
    // Configuration being edited (the attractor list lives in ManualTris)
    ifs::Config3D m_Cfg;
    Mode m_Mode = Mode::AUTOMATIC;
    std::vector<int> m_ManualTris;
    int m_ManualSelected = -1;

    TextField m_MeshPath;
    TextField m_ConfigPath;
    TextField m_PointsPath;
    std::vector<TextField> m_OutFiles;
    std::vector<int> m_OutRes;

    // Mesh
    std::unique_ptr<ifs::Mesh> m_Mesh;
    polyscope::SurfaceMesh* m_PsMesh = nullptr;
    std::string m_MeshInfo;

    // Geodesics: one solver per (method, heat scale), maps cached per triangle
    std::shared_ptr<const ifs::GeodesicSolver> m_Solver;
    ifs::GeodesicMethod m_SolverMethod = ifs::GeodesicMethod::EXACT;
    double m_SolverHeat = -1.0;
    std::map<int, std::shared_ptr<const ifs::ExpMapUV>> m_MapCache;
    static constexpr size_t MaxCachedMaps = 64;

    // Background job
    std::future<MapJobResult> m_Job;
    JobPurpose m_JobPurpose = JobPurpose::SOURCE_PREVIEW;
    Clock::time_point m_JobStart;
    bool m_JobActive = false;

    // Automatic placement preview
    std::shared_ptr<const ifs::ExpMapUV> m_SrcMap;
    std::vector<ifs::Particle> m_Placed;
    std::vector<ifs::MoveStatus> m_PlacedStatus;
    bool m_PreviewDirty = true;
    bool m_ShowSourceField = true;

    // Simulation
    std::unique_ptr<ifs::IFS3D> m_Sys;
    std::unique_ptr<ifs::Simulation3D> m_Sim;
    std::unique_ptr<ifs::TextureAccumulator> m_Acc;
    ifs::Config3D m_RunCfg;     // parameters of the current run
    RunState m_RunState = RunState::IDLE;
    int m_ItersDone = 0;
    double m_SimSeconds = 0.0;
    Clock::time_point m_LastDisplay;
    Clock::time_point m_LastTexture;
    bool m_FinalSplatDone = false;

    // Display options
    int m_MaxDisplayed = 50000;
    float m_FrameBudgetMs = 30.0f;
    bool m_ShowParticles = true;
    bool m_LiveTexture = true;
    int m_PreviewRes = 2048;

    std::string m_Status;
    bool m_StatusError = false;

public:
    App()
    {
        m_Cfg.OutputFiles = { "output.png" };
        m_Cfg.OutputResolutions = { 4096 };
        SyncOutputFields();
        m_ConfigPath.Set("config.json");
    }

    void SetStatus(const std::string& s, bool Error = false)
    {
        m_Status = s;
        m_StatusError = Error;
        (Error ? std::cerr : std::cout) << s << std::endl;
    }

    // ------------------------------------------------------------------ Loading

    void OpenArgument(const std::string& Path)
    {
        if (EndsWithIgnoreCase(Path, ".json"))
        {
            m_ConfigPath.Set(Path);
            LoadConfig(Path);
        }
        else
        {
            m_MeshPath.Set(Path);
            LoadMesh(Path, Path);
        }
    }

    bool LoadMesh(const std::string& Path, const std::string& PathAsWritten)
    {
        if (m_JobActive)
        {
            SetStatus("Wait for the current computation to finish.", true);
            return false;
        }
        std::unique_ptr<ifs::Mesh> M;
        try
        {
            M = std::make_unique<ifs::Mesh>(Path);
        }
        catch (const std::exception& e)
        {
            SetStatus(std::string("Cannot load mesh: ") + e.what(), true);
            return false;
        }
        if (M->NumTriangles() == 0)
        {
            SetStatus("The mesh has no triangles.", true);
            return false;
        }

        ResetSimulation();
        polyscope::removeAllStructures();
        m_PsMesh = nullptr;
        m_Mesh = std::move(M);
        m_Solver.reset();
        m_MapCache.clear();
        m_SrcMap.reset();
        m_Placed.clear();
        m_ManualSelected = -1;
        m_Cfg.InputMesh = PathAsWritten;
        m_Cfg.InputMeshResolved = Path;
        m_MeshPath.Set(PathAsWritten);

        m_PsMesh = polyscope::registerSurfaceMesh("mesh", m_Mesh->Vertices(), m_Mesh->Triangles());
        m_PsMesh->setSelectionMode(polyscope::MeshSelectionMode::FacesOnly);
        m_PsMesh->setSurfaceColor({ 0.85f, 0.85f, 0.87f });
        if (m_Mesh->HasUV())
        {
            const Eigen::MatrixXi& TUV = m_Mesh->UVTris();
            Eigen::MatrixXd Corners(3 * m_Mesh->NumTriangles(), 2);
            for (int t = 0; t < m_Mesh->NumTriangles(); ++t)
                for (int k = 0; k < 3; ++k)
                    Corners.row(3 * t + k) = m_Mesh->UVCoords().row(TUV(t, k));
            m_PsMesh->addParameterizationQuantity("texture uv", Corners);
        }
        polyscope::view::resetCameraToHomeView();

        char Info[256];
        std::snprintf(Info, sizeof(Info), "%d vertices, %d triangles, mean edge %.4g%s%s",
                      m_Mesh->NumVertices(), m_Mesh->NumTriangles(), m_Mesh->MeanEdgeLength(),
                      m_Mesh->HasUV() ? "" : ", NO UVs (textures cannot be baked)",
                      m_Mesh->NumNonManifoldEdges() > 0 ? ", has non-manifold edges" : "");
        m_MeshInfo = Info;

        // Keep triangle indices meaningful
        ClampTriangles();
        m_PreviewDirty = true;
        UpdateMarkers();
        SetStatus("Loaded " + Path + " (" + m_MeshInfo + ").");
        return true;
    }

    void LoadConfig(const std::string& Path)
    {
        ifs::Config3D C;
        try
        {
            C = ifs::Config3D::Load(Path, false);
        }
        catch (const std::exception& e)
        {
            SetStatus(e.what(), true);
            return;
        }
        if (m_JobActive)
        {
            SetStatus("Wait for the current computation to finish.", true);
            return;
        }
        std::string Mesh = C.InputMesh, Resolved = C.InputMeshResolved;
        m_Cfg = C;
        m_ManualTris = C.Attractors;
        m_Mode = C.ManualAttractors() ? Mode::MANUAL : Mode::AUTOMATIC;
        if (m_Mode == Mode::AUTOMATIC && m_Cfg.SourceTri < 0)
            m_Cfg.SourceTri = 0;
        SyncOutputFields();
        if (!Mesh.empty())
            LoadMesh(Resolved, Mesh);
        m_Cfg.InputMesh = Mesh;
        m_Cfg.InputMeshResolved = Resolved;
        m_PreviewDirty = true;
        SetStatus("Loaded configuration " + Path + ".");
    }

    // The configuration as it would be saved
    ifs::Config3D CurrentConfig() const
    {
        ifs::Config3D C = m_Cfg;
        C.Attractors = (m_Mode == Mode::MANUAL) ? m_ManualTris : std::vector<int>();
        C.OutputFiles.clear();
        C.OutputResolutions.clear();
        C.OutputPoints = m_PointsPath.Get();
        for (size_t i = 0; i < m_OutFiles.size(); ++i)
        {
            C.OutputFiles.push_back(m_OutFiles[i].Get());
            C.OutputResolutions.push_back((size_t)std::max(1, m_OutRes[i]));
        }
        return C;
    }

    void SaveConfig(const std::string& Path)
    {
        ifs::Config3D C = CurrentConfig();
        if (m_Mode == Mode::MANUAL && C.Attractors.empty())
        {
            SetStatus("Add at least one attractor before saving a manual configuration.", true);
            return;
        }
        try
        {
            C.Save(Path);
            SetStatus("Configuration saved to " + fs::absolute(fs::u8path(Path)).u8string() + ".");
        }
        catch (const std::exception& e)
        {
            SetStatus(e.what(), true);
        }
    }

    void SyncOutputFields()
    {
        m_PointsPath.Set(m_Cfg.OutputPoints);
        m_OutFiles.clear();
        m_OutRes.clear();
        for (size_t i = 0; i < m_Cfg.OutputFiles.size(); ++i)
        {
            m_OutFiles.emplace_back();
            m_OutFiles.back().Set(m_Cfg.OutputFiles[i]);
            m_OutRes.push_back((int)m_Cfg.OutputResolutions[i]);
        }
    }

    void ClampTriangles()
    {
        if (!m_Mesh)
            return;
        const int NF = m_Mesh->NumTriangles();
        bool Clamped = false;
        if (m_Cfg.SourceTri >= NF)
        {
            m_Cfg.SourceTri = (m_Mode == Mode::MANUAL) ? -1 : 0;
            Clamped = true;
        }
        size_t n = m_ManualTris.size();
        m_ManualTris.erase(std::remove_if(m_ManualTris.begin(), m_ManualTris.end(),
                                          [NF] (int t) { return t < 0 || t >= NF; }),
                           m_ManualTris.end());
        if (Clamped || n != m_ManualTris.size())
            SetStatus("Some triangle indices were out of range for this mesh and were dropped.", true);
    }

    // ------------------------------------------------------------------ Geodesic maps

    // Drops solver and cached maps if the geodesic parameters changed
    void CheckSolverParams()
    {
        bool Changed = m_SolverMethod != m_Cfg.Method ||
                       (m_Cfg.Method == ifs::GeodesicMethod::HEAT && m_SolverHeat != m_Cfg.HeatTimeScale);
        if (!Changed || m_JobActive)
            return;
        m_Solver.reset();
        m_MapCache.clear();
        m_SrcMap.reset();
        m_SolverMethod = m_Cfg.Method;
        m_SolverHeat = m_Cfg.HeatTimeScale;
        m_PreviewDirty = true;
    }

    void StartMapJob(const std::vector<int>& Tris, JobPurpose Purpose)
    {
        if (m_JobActive || !m_Mesh)
            return;
        CheckSolverParams();
        std::vector<int> Missing;
        for (int t : Tris)
            if (m_MapCache.count(t) == 0 && std::find(Missing.begin(), Missing.end(), t) == Missing.end())
                Missing.push_back(t);

        const ifs::Mesh* M = m_Mesh.get();
        std::shared_ptr<const ifs::GeodesicSolver> Solver = m_Solver;
        ifs::GeodesicMethod Method = m_Cfg.Method;
        double Heat = m_Cfg.HeatTimeScale;
        m_JobPurpose = Purpose;
        m_JobStart = Clock::now();
        m_JobActive = true;
        m_Job = std::async(std::launch::async, [M, Solver, Method, Heat, Missing] () {
            MapJobResult R;
            Clock::time_point t0 = Clock::now();
            try
            {
                R.Solver = Solver ? Solver : std::make_shared<const ifs::GeodesicSolver>(*M, Method, Heat);
                std::vector<ifs::ExpMapUV> Maps = ifs::IFS3D::ComputeMaps(*R.Solver, Missing);
                R.Tris = Missing;
                for (auto& Map : Maps)
                    R.Maps.push_back(std::make_shared<const ifs::ExpMapUV>(std::move(Map)));
            }
            catch (const std::exception& e)
            {
                R.Error = e.what();
            }
            R.Seconds = SecondsSince(t0);
            return R;
        });
    }

    void PollJob()
    {
        if (!m_JobActive)
            return;
        if (m_Job.wait_for(std::chrono::seconds(0)) != std::future_status::ready)
            return;
        MapJobResult R = m_Job.get();
        m_JobActive = false;
        if (!R.Error.empty())
        {
            SetStatus("Geodesic computation failed: " + R.Error, true);
            return;
        }
        m_Solver = R.Solver;
        if (m_MapCache.size() + R.Maps.size() > MaxCachedMaps)
            m_MapCache.clear();
        for (size_t i = 0; i < R.Tris.size(); ++i)
            m_MapCache[R.Tris[i]] = R.Maps[i];
        if (!R.Tris.empty())
        {
            char Msg[128];
            std::snprintf(Msg, sizeof(Msg), "Computed %d map(s) with %s geodesics in %.2f s.",
                          (int)R.Tris.size(), ifs::ToString(m_Solver->GetMethod()).c_str(), R.Seconds);
            SetStatus(Msg);
        }
        if (m_JobPurpose == JobPurpose::RUN)
            StartSimulation();
        else
            m_PreviewDirty = true;
    }

    // ------------------------------------------------------------------ Attractors

    std::vector<int> AttractorTriangles() const
    {
        if (m_Mode == Mode::MANUAL)
            return m_ManualTris;
        std::vector<int> Tris;
        for (const auto& P : m_Placed)
            Tris.push_back(P.GetTriangle());
        return Tris;
    }

    Eigen::Vector3d Barycenter(int t) const
    {
        return (m_Mesh->Vertex(m_Mesh->Triangles(t, 0)) + m_Mesh->Vertex(m_Mesh->Triangles(t, 1)) +
                m_Mesh->Vertex(m_Mesh->Triangles(t, 2))) / 3.0;
    }

    // Recomputes the automatic placement when its inputs changed
    void UpdatePreview()
    {
        if (!m_Mesh || m_Mode != Mode::AUTOMATIC || !m_PreviewDirty)
            return;
        CheckSolverParams();
        if (m_Cfg.SourceTri < 0 || m_Cfg.SourceTri >= m_Mesh->NumTriangles())
            return;
        auto It = m_MapCache.find(m_Cfg.SourceTri);
        if (It == m_MapCache.end())
        {
            // Computed in the background; the preview is refreshed when done
            if (!m_JobActive)
                StartMapJob({ m_Cfg.SourceTri }, JobPurpose::SOURCE_PREVIEW);
            return;
        }
        if (m_SrcMap != It->second)
        {
            m_SrcMap = It->second;
            UpdateSourceField();
        }
        m_Placed = ifs::IFS3D::PlaceAttractors(*m_SrcMap, std::max(1, m_Cfg.NumAttractors), m_Cfg.PatternScale,
                                               m_Cfg.StartAngle * ifs::PI / 180.0, &m_PlacedStatus);
        m_PreviewDirty = false;
        UpdateMarkers();
    }

    void UpdateSourceField()
    {
        if (!m_PsMesh || !m_SrcMap)
            return;
        auto* D = m_PsMesh->addVertexDistanceQuantity("source distance", m_SrcMap->GetDistance());
        auto* P = m_PsMesh->addVertexParameterizationQuantity("source log map", m_SrcMap->GetUV(),
                                                              polyscope::ParamCoordsType::WORLD);
        P->setStyle(polyscope::ParamVizStyle::CHECKER);
        P->setCheckerSize(m_Mesh->MeanEdgeLength() * 4.0);
        if (m_ShowSourceField && m_Mode == Mode::AUTOMATIC && m_RunState == RunState::IDLE)
            D->setEnabled(true);
    }

    // Size of the markers: at least a mean edge, and visible at the scale of the whole mesh
    double MarkerScale() const
    {
        double Diag = (m_Mesh->Vertices().colwise().maxCoeff() - m_Mesh->Vertices().colwise().minCoeff()).norm();
        return std::max(0.4 * m_Mesh->MeanEdgeLength(), 0.003 * Diag);
    }

    // Points the camera at the source (automatic mode) or at the attractors (manual mode)
    void FocusCamera(bool Fly = true)
    {
        if (!m_Mesh)
            return;
        std::vector<int> Tris = AttractorTriangles();
        if (m_Cfg.SourceTri >= 0 && m_Cfg.SourceTri < m_Mesh->NumTriangles())
            Tris.push_back(m_Cfg.SourceTri);
        if (Tris.empty())
            return;
        Eigen::Vector3d C = Eigen::Vector3d::Zero(), N = Eigen::Vector3d::Zero();
        for (int t : Tris)
        {
            C += Barycenter(t);
            Eigen::Vector3d a = m_Mesh->Vertex(m_Mesh->Triangles(t, 0)), b = m_Mesh->Vertex(m_Mesh->Triangles(t, 1)),
                            c = m_Mesh->Vertex(m_Mesh->Triangles(t, 2));
            N += (b - a).cross(c - a).normalized();
        }
        C /= (double)Tris.size();
        double Radius = 0.0;
        for (int t : Tris)
            Radius = std::max(Radius, (Barycenter(t) - C).norm());
        if (m_Mode == Mode::AUTOMATIC)
            Radius = std::max(Radius, 1.5 * m_Cfg.PatternScale);
        Radius = std::max(Radius, 10.0 * m_Mesh->MeanEdgeLength());
        if (N.norm() < 1e-12)
            N = Eigen::Vector3d::UnitZ();
        N.normalize();
        Eigen::Vector3d Eye = C + 2.5 * Radius * N;
        polyscope::view::lookAt({ (float)Eye.x(), (float)Eye.y(), (float)Eye.z() },
                                { (float)C.x(), (float)C.y(), (float)C.z() }, Fly);
    }

    void UpdateMarkers()
    {
        if (!m_Mesh)
            return;
        const double r = MarkerScale();

        // Source (or start triangle in manual mode)
        if (m_Cfg.SourceTri >= 0 && m_Cfg.SourceTri < m_Mesh->NumTriangles())
        {
            Eigen::MatrixXd S = Barycenter(m_Cfg.SourceTri).transpose();
            auto* PS = polyscope::registerPointCloud("source", S);
            PS->setPointColor({ 0.9f, 0.15f, 0.1f });
            PS->setPointRadius(1.2 * r, false);
        }
        else if (polyscope::hasPointCloud("source"))
            polyscope::removePointCloud("source");

        // Attractors: exact walk endpoints in automatic mode, barycenters otherwise
        Eigen::MatrixXd A;
        if (m_Mode == Mode::AUTOMATIC)
        {
            A.resize(m_Placed.size(), 3);
            for (size_t i = 0; i < m_Placed.size(); ++i)
                A.row(i) = m_Placed[i].Position3D(*m_Mesh).transpose();
        }
        else
        {
            A.resize(m_ManualTris.size(), 3);
            for (size_t i = 0; i < m_ManualTris.size(); ++i)
                A.row(i) = Barycenter(m_ManualTris[i]).transpose();
        }
        if (A.rows() > 0)
        {
            auto* PA = polyscope::registerPointCloud("attractors", A);
            PA->setPointRadius(1.0 * r, false);
            PA->setPointColor({ 0.1f, 0.35f, 0.9f });
            Eigen::VectorXd Idx = Eigen::VectorXd::LinSpaced(A.rows(), 0, (double)A.rows() - 1);
            auto* Q = PA->addScalarQuantity("index", Idx);
            Q->setColorMap("turbo");
            Q->setEnabled(true);
        }
        else if (polyscope::hasPointCloud("attractors"))
            polyscope::removePointCloud("attractors");
    }

    // ------------------------------------------------------------------ Picking

    void HandlePicking()
    {
        ImGuiIO& io = ImGui::GetIO();
        if (!m_PsMesh || io.WantCaptureMouse || !io.KeyShift || !ImGui::IsMouseClicked(0))
            return;
        PickAt(io.MousePos.x, io.MousePos.y);
    }

public:
    // Same as a shift + click at the given screen coordinates. Returns the picked triangle, or -1.
    int PickAt(float x, float y)
    {
        if (!m_PsMesh)
            return -1;
        polyscope::PickResult Pick = polyscope::pickAtScreenCoords({ x, y });
        if (!Pick.isHit)
            return -1;
        int t = -1;
        if (Pick.structure == m_PsMesh)
        {
            polyscope::SurfaceMeshPickResult R = m_PsMesh->interpretPickResult(Pick);
            if (R.elementType == polyscope::MeshElement::FACE)
                t = (int)R.index;
        }
        else
        {
            // Clicked on a marker or on the particles (which lie on the surface):
            // use the triangle closest to the clicked point
            Eigen::Vector3d P{ Pick.position.x, Pick.position.y, Pick.position.z };
            double Best = std::numeric_limits<double>::infinity();
            for (int f = 0; f < m_Mesh->NumTriangles(); ++f)
            {
                double d = (Barycenter(f) - P).squaredNorm();
                if (d < Best)
                {
                    Best = d;
                    t = f;
                }
            }
        }
        if (t < 0 || t >= m_Mesh->NumTriangles())
            return -1;
        if (m_Mode == Mode::AUTOMATIC)
        {
            m_Cfg.SourceTri = t;
            m_PreviewDirty = true;
        }
        else
        {
            m_ManualTris.push_back(t);
            m_ManualSelected = (int)m_ManualTris.size() - 1;
        }
        UpdateMarkers();
        return t;
    }

    // Scripting helpers (used by the --snapshot mode)
    bool Busy() const
    {
        return m_JobActive || m_RunState == RunState::RUNNING ||
               (m_Mesh && m_Mode == Mode::AUTOMATIC && m_PreviewDirty);
    }
    void SetMode(Mode M) { m_Mode = M; m_PreviewDirty = true; UpdateMarkers(); }
    void Run() { RequestRun(); }
    void SetGpu(bool On) { m_Cfg.Backend = On ? ifs::Backend::AUTO : ifs::Backend::CPU; }
    bool Finished() const { return m_RunState == RunState::FINISHED; }
    void SetStartAngle(double Deg) { m_Cfg.StartAngle = Deg; m_PreviewDirty = true; }
    void Export() { ExportTextures(); }
    void ExportParticles(const std::string& Path) { m_PointsPath.Set(Path); ExportPoints(); }
    void Focus() { FocusCamera(false); }
    void AddAttractor(int t)
    {
        if (m_Mesh && t >= 0 && t < m_Mesh->NumTriangles())
            m_ManualTris.push_back(t);
        UpdateMarkers();
    }
    void ShowParticles(bool Show)
    {
        m_ShowParticles = Show;
        if (polyscope::hasPointCloud("particles"))
            polyscope::getPointCloud("particles")->setEnabled(Show);
    }
    std::string Status() const { return m_Status; }


    // ------------------------------------------------------------------ Simulation

    void ResetSimulation()
    {
        m_Sim.reset();
        m_Sys.reset();
        m_Acc.reset();
        m_RunState = RunState::IDLE;
        m_ItersDone = 0;
        m_SimSeconds = 0.0;
        m_FinalSplatDone = false;
        if (polyscope::hasPointCloud("particles"))
            polyscope::removePointCloud("particles");
    }

    void RequestRun()
    {
        if (!m_Mesh || m_JobActive)
            return;
        ifs::Config3D C = CurrentConfig();
        if (m_Mode == Mode::AUTOMATIC)
        {
            UpdatePreview();
            if (m_PreviewDirty || m_Placed.empty())
            {
                SetStatus("The source map is not ready yet.", true);
                return;
            }
        }
        std::vector<int> Tris = AttractorTriangles();
        if (Tris.empty())
        {
            SetStatus("No attractors: shift + click on the mesh to add some.", true);
            return;
        }
        try
        {
            C.InputMesh = C.InputMesh.empty() ? std::string("mesh.obj") : C.InputMesh;
            C.Validate();
        }
        catch (const std::exception& e)
        {
            SetStatus(e.what(), true);
            return;
        }
        ResetSimulation();
        m_RunCfg = C;
        StartMapJob(Tris, JobPurpose::RUN);
    }

    void StartSimulation()
    {
        std::vector<int> Tris = AttractorTriangles();
        std::vector<ifs::ExpMapUV> Maps;
        for (int t : Tris)
        {
            auto It = m_MapCache.find(t);
            if (It == m_MapCache.end())
            {
                SetStatus("Internal error: missing attractor map.", true);
                return;
            }
            Maps.push_back(*It->second);
        }
        try
        {
            int Start = m_RunCfg.SourceTri;
            if (m_Mode == Mode::MANUAL && (Start < 0 || Start >= m_Mesh->NumTriangles()))
                Start = -1;
            m_Sys = std::make_unique<ifs::IFS3D>(*m_Mesh, std::move(Maps), m_RunCfg.AttractionFactor, Start);
            m_Sim = std::make_unique<ifs::Simulation3D>(*m_Sys, m_RunCfg.NumParticles, m_RunCfg.SimType, m_RunCfg.Seed,
                                                          EffectiveBackend(m_RunCfg));
            if (m_Mesh->HasUV() && !m_RunCfg.OutputResolutions.empty())
                m_Acc = std::make_unique<ifs::TextureAccumulator>(*m_Mesh, m_RunCfg.OutputResolutions);
        }
        catch (const std::exception& e)
        {
            ResetSimulation();
            SetStatus(std::string("Cannot start the simulation: ") + e.what(), true);
            return;
        }
        m_RunState = RunState::RUNNING;
        m_ItersDone = 0;
        m_SimSeconds = 0.0;
        m_LastDisplay = m_LastTexture = Clock::now();
        if (m_PsMesh)
        {
            if (auto* Q = m_PsMesh->getQuantity("source distance"))
                Q->setEnabled(false);
        }
        UpdateParticles();
        SetStatus(m_Sim->GetBackend() == ifs::Backend::OPENCL
                      ? "Simulation started on " + ifs::gpu::DeviceDescription() + "."
                      : std::string("Simulation started on the CPU."));
    }

    void StepSimulation(int MaxSteps)
    {
        if (!m_Sim || m_RunState == RunState::FINISHED)
            return;
        const int NIters = m_RunCfg.NumIterations;
        const int AccumFrom = m_RunCfg.AccumulationStart();
        Clock::time_point t0 = Clock::now();
        int Done = 0;
        while (m_ItersDone < NIters && Done < MaxSteps)
        {
            m_Sim->ApplyStep();
            ++m_ItersDone;
            ++Done;
            if (m_Acc && m_ItersDone > AccumFrom && m_ItersDone < NIters)
                m_Acc->Splat(*m_Sim);
            if (SecondsSince(t0) * 1000.0 > m_FrameBudgetMs)
                break;
        }
        m_SimSeconds += SecondsSince(t0);
        if (m_ItersDone >= NIters)
        {
            if (m_Acc && !m_FinalSplatDone)
                m_Acc->Splat(*m_Sim);
            m_FinalSplatDone = true;
            m_RunState = RunState::FINISHED;
            char Msg[160];
            std::snprintf(Msg, sizeof(Msg), "Simulation finished on the %s: %d iterations in %.2f s.",
                          m_Sim->GetBackend() == ifs::Backend::OPENCL ? "GPU" : "CPU", NIters, m_SimSeconds);
            SetStatus(Msg);
            UpdateParticles();
            UpdateTexture();
            return;
        }
        if (SecondsSince(m_LastDisplay) > 0.2)
        {
            UpdateParticles();
            m_LastDisplay = Clock::now();
        }
        if (m_LiveTexture && SecondsSince(m_LastTexture) > 2.0)
        {
            UpdateTexture();
            m_LastTexture = Clock::now();
        }
    }

    void UpdateParticles()
    {
        if (!m_Sim)
            return;
        const int N = m_Sim->NumParticles();
        const int Shown = std::max(1, std::min(N, m_MaxDisplayed));
        Eigen::MatrixXd P(Shown, 3);
        for (int i = 0; i < Shown; ++i)
        {
            // Evenly spread over the particles (all of them start at the same point)
            int k = (int)(((long long)i * N) / Shown);
            P.row(i) = m_Sim->GetParticle(k).Position3D(*m_Mesh).transpose();
        }
        auto* PC = polyscope::registerPointCloud("particles", P);
        PC->setPointRadius(0.12 * MarkerScale(), false);
        PC->setPointColor({ 0.05f, 0.05f, 0.05f });
        PC->setEnabled(m_ShowParticles);
    }

    // Shows the smallest output texture on the mesh, max-pooled down to the preview size
    void UpdateTexture()
    {
        if (!m_Acc || !m_PsMesh || m_Acc->NumTextures() == 0)
            return;
        size_t Best = 0;
        for (size_t i = 1; i < m_Acc->NumTextures(); ++i)
            if (m_Acc->GetSize(i) < m_Acc->GetSize(Best))
                Best = i;
        const size_t S = m_Acc->GetSize(Best);
        const std::vector<unsigned char>& Buf = m_Acc->GetBuffer(Best);
        const size_t F = std::max<size_t>(1, (S + (size_t)m_PreviewRes - 1) / (size_t)m_PreviewRes);
        const size_t D = (S + F - 1) / F;
        std::vector<float> Img(D * D, 1.0f);
        for (size_t y = 0; y < S; ++y)
            for (size_t x = 0; x < S; ++x)
                if (Buf[y * S + x])
                    Img[(y / F) * D + (x / F)] = 0.0f;
        // Row y of the accumulator holds v = y / S: the first row is the bottom one
        auto* Q = m_PsMesh->addTextureScalarQuantity("ifs texture", "texture uv", D, D, Img,
                                                     polyscope::ImageOrigin::LowerLeft);
        Q->setColorMap("gray");
        Q->setMapRange({ 0.0, 1.0 });
        Q->setEnabled(true);
    }

    // Textures can be baked only on meshes with a UV map (and are not an issue before loading one)
    bool TexturesAvailable() const { return !m_Mesh || m_Mesh->HasUV(); }

    // An OpenCL device usable for GPU acceleration (checked once: it compiles the kernels)
    static bool GpuAvailable()
    {
        static const bool Available = ifs::gpu::Resolve(ifs::Backend::AUTO) == ifs::Backend::OPENCL;
        return Available;
    }

    // Backend of the next run: the configured one, or the CPU if no GPU is usable
    ifs::Backend EffectiveBackend(const ifs::Config3D& C) const
    {
        return (C.Backend != ifs::Backend::CPU && GpuAvailable()) ? C.Backend : ifs::Backend::CPU;
    }

    void DrawGpuToggle()
    {
        const bool Available = GpuAvailable();
        bool Enabled = Available && m_Cfg.Backend != ifs::Backend::CPU;
        ImGui::BeginDisabled(!Available);
        if (ImGui::Checkbox("GPU acceleration (OpenCL)", &Enabled))
            m_Cfg.Backend = Enabled ? ifs::Backend::AUTO : ifs::Backend::CPU;
        ImGui::EndDisabled();
        std::string Info;
        if (!ifs::gpu::Compiled())
            Info = "Not available: built without OpenCL support.";
        else if (!Available)
            Info = "No usable OpenCL GPU (" + ifs::gpu::DeviceDescription() + "); "
                   "set IFS_OPENCL_DEVICE to choose a device.";
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("Simulate the particles and splat the textures on the GPU.\n"
                              "Results are the same as on the CPU. The geodesic maps are\n"
                              "always computed on the CPU.%s%s", Info.empty() ? "" : "\n\n", Info.c_str());
        const std::string Line = Available ? "Device: " + ifs::gpu::DeviceDescription() : Info;
        ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
        ImGui::TextWrapped("%s", Line.c_str());
        ImGui::PopStyleColor();
        if (m_Sim && m_Sim->GetBackend() != ifs::gpu::Resolve(EffectiveBackend(m_Cfg)))
            ImGui::TextDisabled("The change applies on the next run.");
    }

    void ExportPoints()
    {
        const std::string Path = m_PointsPath.Get();
        if (!m_Sim || Path.empty())
            return;
        try
        {
            ifs::ExportPointCloud(Path, *m_Sim);
            SetStatus("Exported " + std::to_string(m_Sim->NumParticles()) + " particles to " +
                      fs::absolute(fs::u8path(Path)).u8string() + ".");
        }
        catch (const std::exception& e)
        {
            SetStatus(e.what(), true);
        }
    }

    void ExportTextures()
    {
        if (!m_Acc)
        {
            SetStatus("Nothing to export: run a simulation on a mesh with UVs first.", true);
            return;
        }
        // Include the current positions, as the command line application does at the end
        ifs::TextureAccumulator Acc = *m_Acc;
        if (!m_FinalSplatDone && m_Sim)
            Acc.Splat(*m_Sim);
        std::string Msg;
        bool Ok = true;
        for (size_t i = 0; i < m_RunCfg.OutputFiles.size() && i < Acc.NumTextures(); ++i)
        {
            const std::string& F = m_RunCfg.OutputFiles[i];
            if (Acc.GetImage(i).Export(F))
                Msg += (Msg.empty() ? "Exported " : ", ") + fs::absolute(fs::u8path(F)).u8string();
            else
            {
                Ok = false;
                Msg += (Msg.empty() ? "" : "; ") + std::string("cannot write ") + F;
            }
        }
        SetStatus(Msg + '.', !Ok);
    }

    // ------------------------------------------------------------------ GUI

    void Frame()
    {
        PollJob();
        HandlePicking();
        UpdatePreview();
        if (m_RunState == RunState::RUNNING)
            StepSimulation(1 << 30);

        ImGui::PushItemWidth(150);
        DrawFilePanel();
        DrawPlacementPanel();
        DrawParameterPanel();
        DrawSimulationPanel();
        DrawOutputPanel();
        ImGui::PopItemWidth();

        if (!m_Status.empty())
        {
            ImGui::Separator();
            ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + 420.0f);
            if (m_StatusError)
                ImGui::TextColored(ImVec4(1.0f, 0.4f, 0.3f, 1.0f), "%s", m_Status.c_str());
            else
                ImGui::TextUnformatted(m_Status.c_str());
            ImGui::PopTextWrapPos();
        }
    }

    void DrawFilePanel()
    {
        if (!ImGui::CollapsingHeader("Files", ImGuiTreeNodeFlags_DefaultOpen))
            return;
        ImGui::InputText("##mesh", m_MeshPath.Buf, sizeof(m_MeshPath.Buf));
        ImGui::SameLine();
        if (ImGui::Button("Load mesh"))
        {
            std::string p = m_MeshPath.Get();
            LoadMesh(p, p);
        }
        ImGui::InputText("##config", m_ConfigPath.Buf, sizeof(m_ConfigPath.Buf));
        ImGui::SameLine();
        if (ImGui::Button("Load config"))
            LoadConfig(m_ConfigPath.Get());
        ImGui::SameLine();
        if (ImGui::Button("Save config"))
            SaveConfig(m_ConfigPath.Get());
        if (m_Mesh)
            ImGui::TextDisabled("%s", m_MeshInfo.c_str());
        else
            ImGui::TextDisabled("No mesh loaded.");
    }

    void DrawPlacementPanel()
    {
        if (!ImGui::CollapsingHeader("Attractors", ImGuiTreeNodeFlags_DefaultOpen))
            return;
        int ModeI = (int)m_Mode;
        bool ModeChanged = ImGui::RadioButton("Around source", &ModeI, 0);
        ImGui::SameLine();
        ModeChanged |= ImGui::RadioButton("Manual", &ModeI, 1);
        if (ModeChanged && ModeI != (int)m_Mode)
        {
            m_Mode = (Mode)ModeI;
            if (m_Mode == Mode::AUTOMATIC && m_Cfg.SourceTri < 0)
                m_Cfg.SourceTri = 0;
            m_PreviewDirty = true;
            UpdateMarkers();
        }
        const int NF = m_Mesh ? m_Mesh->NumTriangles() : 0;

        if (m_Mode == Mode::AUTOMATIC)
        {
            ImGui::TextDisabled("Shift + click on the mesh to set the source.");
            int Src = m_Cfg.SourceTri;
            if (ImGui::InputInt("source_tri", &Src) && NF > 0)
            {
                m_Cfg.SourceTri = std::max(0, std::min(NF - 1, Src));
                m_PreviewDirty = true;
                UpdateMarkers();
            }
            if (ImGui::SliderInt("num_attractors", &m_Cfg.NumAttractors, 1, 16))
                m_PreviewDirty = true;
            if (ImGui::InputInt("##numattr", &m_Cfg.NumAttractors))
            {
                m_Cfg.NumAttractors = std::max(1, m_Cfg.NumAttractors);
                m_PreviewDirty = true;
            }
            double Scale = m_Cfg.PatternScale;
            double MaxScale = m_SrcMap ? std::max(1e-6, m_SrcMap->GetDistance().maxCoeff()) : 10.0;
            float ScaleF = (float)Scale;
            if (ImGui::SliderFloat("pattern_scale", &ScaleF, 0.0f, (float)MaxScale, "%.4g"))
            {
                m_Cfg.PatternScale = std::max(1e-9, (double)ScaleF);
                m_PreviewDirty = true;
            }
            if (ImGui::InputDouble("##scale", &m_Cfg.PatternScale, 0.0, 0.0, "%.6g"))
            {
                m_Cfg.PatternScale = std::max(1e-9, m_Cfg.PatternScale);
                m_PreviewDirty = true;
            }
            float Angle = (float)m_Cfg.StartAngle;
            if (ImGui::SliderFloat("start_angle (deg)", &Angle, 0.0f, 360.0f, "%.1f"))
            {
                m_Cfg.StartAngle = Angle;
                m_PreviewDirty = true;
            }
            if (m_JobActive && m_JobPurpose == JobPurpose::SOURCE_PREVIEW)
                ImGui::TextDisabled("Computing the source map... (%.1f s)", SecondsSince(m_JobStart));
            int Early = 0;
            for (auto s : m_PlacedStatus)
                Early += (s != ifs::MoveStatus::OK);
            if (Early > 0 && !m_PreviewDirty)
                ImGui::TextColored(ImVec4(1.0f, 0.7f, 0.2f, 1.0f),
                                   "%d attractor(s) stopped early (boundary or degenerate area).", Early);
            if (ImGui::Checkbox("Show source distance", &m_ShowSourceField) && m_PsMesh)
                if (auto* Q = m_PsMesh->getQuantity("source distance"))
                    Q->setEnabled(m_ShowSourceField);
            if (ImGui::Button("Focus camera"))
                FocusCamera();
            ImGui::SameLine();
            if (!m_Placed.empty() && ImGui::Button("Convert to manual attractors"))
            {
                m_ManualTris = AttractorTriangles();
                m_Mode = Mode::MANUAL;
                UpdateMarkers();
            }
        }
        else
        {
            ImGui::TextDisabled("Shift + click on the mesh to add an attractor.");
            ImGui::TextDisabled("Order matters for avoid_neighbor / avoid_opposite.");
            ImGui::BeginChild("attrlist", ImVec2(0, std::min(200.0f, 24.0f * (float)m_ManualTris.size() + 8.0f)), true);
            int Remove = -1, MoveUp = -1, MoveDown = -1;
            for (int i = 0; i < (int)m_ManualTris.size(); ++i)
            {
                ImGui::PushID(i);
                char Label[64];
                std::snprintf(Label, sizeof(Label), "#%d: triangle %d", i, m_ManualTris[i]);
                if (ImGui::Selectable(Label, m_ManualSelected == i, 0, ImVec2(150, 0)))
                    m_ManualSelected = i;
                ImGui::SameLine();
                if (ImGui::SmallButton("up") && i > 0) MoveUp = i;
                ImGui::SameLine();
                if (ImGui::SmallButton("down") && i + 1 < (int)m_ManualTris.size()) MoveDown = i;
                ImGui::SameLine();
                if (ImGui::SmallButton("remove")) Remove = i;
                ImGui::PopID();
            }
            ImGui::EndChild();
            bool Changed = false;
            if (MoveUp > 0) { std::swap(m_ManualTris[MoveUp], m_ManualTris[MoveUp - 1]); Changed = true; }
            if (MoveDown >= 0) { std::swap(m_ManualTris[MoveDown], m_ManualTris[MoveDown + 1]); Changed = true; }
            if (Remove >= 0) { m_ManualTris.erase(m_ManualTris.begin() + Remove); m_ManualSelected = -1; Changed = true; }
            static int AddTri = 0;
            ImGui::InputInt("##addtri", &AddTri);
            ImGui::SameLine();
            if (ImGui::Button("Add triangle") && NF > 0)
            {
                m_ManualTris.push_back(std::max(0, std::min(NF - 1, AddTri)));
                Changed = true;
            }
            ImGui::SameLine();
            if (ImGui::Button("Focus"))
                FocusCamera();
            ImGui::SameLine();
            if (ImGui::Button("Clear"))
            {
                m_ManualTris.clear();
                Changed = true;
            }
            bool HasStart = m_Cfg.SourceTri >= 0;
            if (ImGui::Checkbox("Custom start triangle", &HasStart))
            {
                m_Cfg.SourceTri = HasStart ? 0 : -1;
                Changed = true;
            }
            if (HasStart)
            {
                int Src = m_Cfg.SourceTri;
                if (ImGui::InputInt("source_tri (start)", &Src) && NF > 0)
                {
                    m_Cfg.SourceTri = std::max(0, std::min(NF - 1, Src));
                    Changed = true;
                }
            }
            else
                ImGui::TextDisabled("Particles start at the first attractor.");
            if (Changed)
                UpdateMarkers();
        }
    }

    void DrawParameterPanel()
    {
        if (!ImGui::CollapsingHeader("Parameters", ImGuiTreeNodeFlags_DefaultOpen))
            return;
        float Attr = (float)m_Cfg.AttractionFactor;
        if (ImGui::SliderFloat("attraction_factor", &Attr, 0.0f, 1.0f, "%.4f"))
            m_Cfg.AttractionFactor = Attr;
        int SimT = (int)m_Cfg.SimType;
        if (ImGui::Combo("simulation_type", &SimT, SimTypeNames, IM_ARRAYSIZE(SimTypeNames)))
            m_Cfg.SimType = (ifs::SimulationType)SimT;

        ImGui::BeginDisabled(m_JobActive);
        int Method = (int)m_Cfg.Method;
        if (ImGui::Combo("geodesic_method", &Method, MethodNames, IM_ARRAYSIZE(MethodNames)))
        {
            m_Cfg.Method = (ifs::GeodesicMethod)Method;
            m_PreviewDirty = true;
        }
        if (m_Cfg.Method == ifs::GeodesicMethod::HEAT)
        {
            if (ImGui::InputDouble("heat_time_scale", &m_Cfg.HeatTimeScale, 0.1, 1.0, "%.4g"))
            {
                m_Cfg.HeatTimeScale = std::max(1e-6, m_Cfg.HeatTimeScale);
                m_PreviewDirty = true;
            }
        }
        ImGui::EndDisabled();

        if (ImGui::InputInt("num_parts", &m_Cfg.NumParticles, 1000, 100000))
            m_Cfg.NumParticles = std::max(1, m_Cfg.NumParticles);
        if (ImGui::InputInt("num_iters", &m_Cfg.NumIterations, 10, 100))
            m_Cfg.NumIterations = std::max(1, m_Cfg.NumIterations);
        // Accumulation only affects the textures
        ImGui::BeginDisabled(!TexturesAvailable());
        bool Accum = m_Cfg.AccumulateFrom >= 0;
        if (ImGui::Checkbox("Accumulate over iterations", &Accum))
            m_Cfg.AccumulateFrom = Accum ? std::min(20, m_Cfg.NumIterations) : -1;
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip(TexturesAvailable() ? "Splat the particles at every iteration after accumulate_from,\n"
                                                    "instead of only their final positions."
                                                  : "The mesh has no UV map: no texture is accumulated.");
        if (Accum)
        {
            if (ImGui::InputInt("accumulate_from", &m_Cfg.AccumulateFrom))
                m_Cfg.AccumulateFrom = std::max(0, std::min(m_Cfg.NumIterations, m_Cfg.AccumulateFrom));
        }
        ImGui::EndDisabled();
        ImGui::InputInt("seed", &m_Cfg.Seed);
    }

    void DrawSimulationPanel()
    {
        if (!ImGui::CollapsingHeader("Simulation", ImGuiTreeNodeFlags_DefaultOpen))
            return;
        DrawGpuToggle();
        bool Busy = m_JobActive;
        ImGui::BeginDisabled(Busy || !m_Mesh);
        if (ImGui::Button(m_RunState == RunState::IDLE ? "Run" : "Restart"))
            RequestRun();
        ImGui::EndDisabled();
        if (m_RunState == RunState::RUNNING || m_RunState == RunState::PAUSED)
        {
            ImGui::SameLine();
            if (ImGui::Button(m_RunState == RunState::RUNNING ? "Pause" : "Resume"))
            {
                m_RunState = (m_RunState == RunState::RUNNING) ? RunState::PAUSED : RunState::RUNNING;
                if (m_RunState == RunState::PAUSED)
                {
                    UpdateParticles();
                    UpdateTexture();
                }
            }
            if (m_RunState == RunState::PAUSED)
            {
                ImGui::SameLine();
                if (ImGui::Button("Step"))
                {
                    StepSimulation(1);
                    UpdateParticles();
                }
            }
        }
        if (m_RunState != RunState::IDLE)
        {
            ImGui::SameLine();
            if (ImGui::Button("Clear"))
            {
                ResetSimulation();
                if (m_PsMesh)
                    m_PsMesh->removeQuantity("ifs texture");
            }
        }

        if (Busy && m_JobPurpose == JobPurpose::RUN)
            ImGui::Text("Computing attractor maps... (%.1f s)", SecondsSince(m_JobStart));
        if (m_Sim)
        {
            const int N = m_RunCfg.NumIterations;
            char Overlay[64];
            std::snprintf(Overlay, sizeof(Overlay), "%d / %d", m_ItersDone, N);
            ImGui::ProgressBar((float)m_ItersDone / (float)std::max(1, N), ImVec2(-1, 0), Overlay);
            ImGui::Text("%.2f s of computation on the %s, %.1f ms/iteration", m_SimSeconds,
                        m_Sim->GetBackend() == ifs::Backend::OPENCL ? "GPU" : "CPU",
                        m_ItersDone > 0 ? 1000.0 * m_SimSeconds / m_ItersDone : 0.0);
            long long Irregular = m_Sim->NumIrregularMoves();
            if (Irregular > 0)
            {
                std::string S = "Moves ended early:";
                const auto& Stats = m_Sim->GetMoveStats();
                for (int s = 1; s < (int)Stats.size(); ++s)
                    if (Stats[s] > 0)
                    {
                        S += " ";
                        S += ifs::ToString((ifs::MoveStatus)s);
                        S += "=";
                        S += std::to_string(Stats[s]);
                    }
                ImGui::TextColored(ImVec4(1.0f, 0.7f, 0.2f, 1.0f), "%s", S.c_str());
            }
            if (!m_Acc && m_Mesh && !m_Mesh->HasUV())
                ImGui::TextDisabled("The mesh has no UVs: no texture is accumulated.");
        }

        if (ImGui::TreeNode("Display"))
        {
            if (ImGui::Checkbox("Show particles", &m_ShowParticles) && polyscope::hasPointCloud("particles"))
                polyscope::getPointCloud("particles")->setEnabled(m_ShowParticles);
            if (ImGui::InputInt("Max displayed particles", &m_MaxDisplayed, 10000, 100000))
            {
                m_MaxDisplayed = std::max(1, m_MaxDisplayed);
                UpdateParticles();
            }
            ImGui::BeginDisabled(!TexturesAvailable());
            ImGui::Checkbox("Live texture preview", &m_LiveTexture);
            if (ImGui::InputInt("Preview resolution", &m_PreviewRes, 256, 1024))
            {
                m_PreviewRes = std::max(64, std::min(8192, m_PreviewRes));
                UpdateTexture();
            }
            ImGui::EndDisabled();
            ImGui::SliderFloat("Frame budget (ms)", &m_FrameBudgetMs, 5.0f, 500.0f, "%.0f");
            ImGui::TreePop();
        }
    }

    void DrawOutputPanel()
    {
        if (!ImGui::CollapsingHeader("Output", ImGuiTreeNodeFlags_DefaultOpen))
            return;
        ImGui::TextDisabled("Relative paths are relative to the working directory.");

        // Textures (need a UV map)
        ImGui::SeparatorText("Textures");
        if (!TexturesAvailable())
            ImGui::TextColored(ImVec4(1.0f, 0.7f, 0.2f, 1.0f), "The mesh has no UV map: textures are disabled.");
        ImGui::BeginDisabled(!TexturesAvailable());
        int Remove = -1;
        for (int i = 0; i < (int)m_OutFiles.size(); ++i)
        {
            ImGui::PushID(i);
            ImGui::PushItemWidth(200);
            ImGui::InputText("##file", m_OutFiles[i].Buf, sizeof(m_OutFiles[i].Buf));
            ImGui::PopItemWidth();
            ImGui::SameLine();
            ImGui::PushItemWidth(80);
            if (ImGui::InputInt("##res", &m_OutRes[i], 0, 0))
                m_OutRes[i] = std::max(1, std::min(65536, m_OutRes[i]));
            ImGui::PopItemWidth();
            ImGui::SameLine();
            if (ImGui::SmallButton("x"))
                Remove = i;
            ImGui::PopID();
        }
        if (Remove >= 0)
        {
            m_OutFiles.erase(m_OutFiles.begin() + Remove);
            m_OutRes.erase(m_OutRes.begin() + Remove);
        }
        if (ImGui::Button("Add output"))
        {
            m_OutFiles.emplace_back();
            m_OutFiles.back().Set("output-" + std::to_string(m_OutFiles.size()) + ".png");
            m_OutRes.push_back(2048);
        }
        ImGui::SameLine();
        ImGui::BeginDisabled(!m_Acc);
        if (ImGui::Button("Export textures"))
            ExportTextures();
        ImGui::EndDisabled();
        if (m_Acc)
            ImGui::TextDisabled("Exports use the files and resolutions of the last run.");
        ImGui::EndDisabled();

        // Point cloud
        ImGui::SeparatorText("Particles");
        ImGui::PushItemWidth(200);
        ImGui::InputTextWithHint("output_points", "particles.ply", m_PointsPath.Buf, sizeof(m_PointsPath.Buf));
        ImGui::PopItemWidth();
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("Point cloud of the final particle positions: .ply (with triangle\n"
                              "and barycentric coordinates), .obj or .xyz. Leave empty for none.");
        ImGui::BeginDisabled(!m_Sim || m_PointsPath.Get().empty());
        if (ImGui::Button(m_RunState == RunState::FINISHED || !m_Sim ? "Export particles" : "Export current particles"))
            ExportPoints();
        ImGui::EndDisabled();
    }
};

} // anonymous namespace


namespace
{

// Advances the viewer until the app is idle (or the timeout expires)
bool WaitIdle(App& A, double TimeoutSec = 600.0)
{
    Clock::time_point t0 = Clock::now();
    do
    {
        polyscope::frameTick();
        if (polyscope::windowRequestsClose())
            return false;
    } while (A.Busy() && SecondsSince(t0) < TimeoutSec);
    for (int i = 0; i < 3; ++i)
        polyscope::frameTick();
    return !A.Busy();
}

// Scripted session for testing: exercises both placement modes and saves screenshots
int Snapshot(App& A, const std::string& Prefix, bool CanPick)
{
    auto Shot = [&] (const char* Name) {
        std::string F = Prefix + "-" + Name + ".png";
        polyscope::ScreenshotOptions O;
        O.transparentBackground = false;
        O.includeUI = true;
        polyscope::screenshot(F, O);
        std::cout << "Snapshot " << F << ": " << A.Status() << std::endl;
    };
    if (!WaitIdle(A)) return EXIT_FAILURE;
    A.Focus();
    for (int i = 0; i < 5; ++i) polyscope::frameTick();
    Shot("1-source");
    A.SetStartAngle(30.0);
    if (!WaitIdle(A)) return EXIT_FAILURE;
    Shot("2-angle");
    A.Run();
    if (!WaitIdle(A) || !A.Finished()) return EXIT_FAILURE;
    Shot("3-run");
    A.ExportParticles(Prefix + "-particles.ply");
    A.ShowParticles(false);
    for (int i = 0; i < 3; ++i) polyscope::frameTick();
    Shot("3b-texture");
    A.ShowParticles(true);
    A.Export();

    A.SetMode(App::Mode::MANUAL);
    A.Focus();
    for (int i = 0; i < 3; ++i) polyscope::frameTick();
    const float W = (float)polyscope::view::windowWidth, H = (float)polyscope::view::windowHeight;
    int Picked = 0;
    for (float dx : { 0.40f, 0.44f, 0.48f })
        Picked += (A.PickAt(dx * W, 0.5f * H) >= 0);
    if (!CanPick)
    {
        // The mock backend renders nothing, so there is nothing to pick
        for (int t : { 0, 1, 2 })
            A.AddAttractor(t);
        Picked = 3;
    }
    std::cout << "Picked " << Picked << " attractors." << std::endl;
    if (!WaitIdle(A)) return EXIT_FAILURE;
    Shot("4-manual");
    A.Run();
    if (!WaitIdle(A) || !A.Finished()) return EXIT_FAILURE;
    Shot("5-manual-run");
    A.SetGpu(false);
    A.Run();
    if (!WaitIdle(A) || !A.Finished()) return EXIT_FAILURE;
    Shot("6-manual-run-cpu");
    return Picked == 3 ? EXIT_SUCCESS : EXIT_FAILURE;
}

} // anonymous namespace


int main(int argc, char** argv)
{
    std::string Input, SnapshotPrefix, Backend;
    for (int i = 1; i < argc; ++i)
    {
        std::string a = argv[i];
        if (a == "-h" || a == "--help")
        {
            std::cout << "Usage: " << argv[0] << " [config.json | mesh.obj] [--snapshot <prefix>] [--backend <name>]\n"
                      << "  --snapshot  run a scripted session (testing) and save screenshots\n"
                      << "  --backend   Polyscope backend, e.g. openGL_mock to run without a display" << std::endl;
            return EXIT_SUCCESS;
        }
        else if (a == "--snapshot" && i + 1 < argc)
            SnapshotPrefix = argv[++i];
        else if (a == "--backend" && i + 1 < argc)
            Backend = argv[++i];
        else if (Input.empty() && a.rfind("--", 0) != 0)
            Input = a;
        else
        {
            std::cerr << "Unexpected argument " << a << " (see --help)." << std::endl;
            return EXIT_FAILURE;
        }
    }

    polyscope::options::programName = "Manifold IFS";
    polyscope::view::windowWidth = 1600;
    polyscope::view::windowHeight = 1000;
    polyscope::options::printPrefix = "[ifs] ";
    polyscope::options::ssaaFactor = 2;
    polyscope::options::groundPlaneMode = polyscope::GroundPlaneMode::ShadowOnly;
    polyscope::options::buildDefaultGuiPanels = true;
    try
    {
        polyscope::init(Backend);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Cannot initialize the viewer: " << e.what() << std::endl;
        return EXIT_FAILURE;
    }

    App A;
    if (!Input.empty())
        A.OpenArgument(Input);
    polyscope::state::userCallback = [&A] () { A.Frame(); };
    if (!SnapshotPrefix.empty())
        return Snapshot(A, SnapshotPrefix, Backend != "openGL_mock");
    polyscope::show();
    return EXIT_SUCCESS;
}
