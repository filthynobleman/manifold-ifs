/**
 * @file        tests.cpp
 *
 * @brief       Self-contained test suite (no external framework), driven by CTest.
 *              Usage: IFSTests <mesh|geodesics|walk|traversal|image|config|points|gpu|all>
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include <ifs/2d/ifs2d.hpp>
#include <ifs/2d/simulation2d.hpp>
#include <ifs/3d/config3d.hpp>
#include <ifs/3d/mesh.hpp>
#include <ifs/3d/pointcloud.hpp>
#include <ifs/3d/geodesics.hpp>
#include <ifs/3d/expuv.hpp>
#include <ifs/3d/particle.hpp>
#include <ifs/3d/ifs3d.hpp>
#include <ifs/3d/simulation3d.hpp>
#include <ifs/gpu/opencl.hpp>
#include <ifs/utils/baker.hpp>
#include <ifs/utils/image.hpp>
#include <ifs/utils/utils.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>


namespace
{

int g_Failures = 0;

#define CHECK(cond, msg)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            ++g_Failures;                                                       \
            std::cerr << "  FAILED: " << msg << "  [" #cond "]  ("             \
                      << __FILE__ << ':' << __LINE__ << ")" << std::endl;      \
        }                                                                       \
    } while (0)

std::string Sample(const std::string& Name)
{
    return std::string(IFS_SAMPLES_DIR) + "/meshes/" + Name;
}

double Seconds(std::chrono::steady_clock::time_point Start)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - Start).count();
}

double Percentile(std::vector<double> v, double p)
{
    if (v.empty())
        return 0.0;
    std::sort(v.begin(), v.end());
    size_t i = std::min(v.size() - 1, (size_t)std::floor(p * (v.size() - 1)));
    return v[i];
}

bool ValidPosition(const ifs::Particle& P, const ifs::Mesh& M)
{
    const Eigen::Vector3d& L = P.Position();
    return P.GetTriangle() >= 0 && P.GetTriangle() < M.NumTriangles() &&
           L.allFinite() && (L.array() >= -1e-12).all() && std::abs(L.sum() - 1.0) < 1e-9;
}


// Adjacency must be symmetric and adjacent triangles must share the crossed edge
void TestMesh()
{
    for (const char* Name : { "bird.obj", "icosphere.obj", "pocket.obj", "cats.obj" })
    {
        ifs::Mesh M(Sample(Name));
        int Bad = 0;
        for (int t = 0; t < M.NumTriangles(); ++t)
        {
            for (int e = 0; e < 3; ++e)
            {
                int n = M.TriTriAdj(t, e);
                if (n < 0)
                    continue;
                int ee = M.EdgeCross(t, e);
                if (M.TriTriAdj(n, ee) != t || M.EdgeCross(n, ee) != e)
                    ++Bad;
                // Same unordered edge
                int a = M.Triangles(t, (e + 1) % 3), b = M.Triangles(t, (e + 2) % 3);
                int c = M.Triangles(n, (ee + 1) % 3), d = M.Triangles(n, (ee + 2) % 3);
                if (std::min(a, b) != std::min(c, d) || std::max(a, b) != std::max(c, d))
                    ++Bad;
                // Same-direction flag must agree with the actual vertex order
                if (M.EdgeSameDirection(t, e) != (a == c))
                    ++Bad;
            }
            // Barycentric gradients: sum to zero, and grad(lambda_k) . (x_k - x_j) = 1
            const Eigen::Matrix3d& G = M.BaryGradient(t);
            if (M.Area(t) > 0.0)
            {
                Eigen::Vector3d s = G.colwise().sum().transpose();
                double Scale = G.cwiseAbs().maxCoeff();
                if (s.norm() > 1e-9 * Scale)
                    ++Bad;
                Eigen::Vector3d e01 = M.Vertex(M.Triangles(t, 0)) - M.Vertex(M.Triangles(t, 1));
                if (std::abs(G.row(0).dot(e01) - 1.0) > 1e-6)
                    ++Bad;
            }
        }
        std::cout << "  " << Name << ": " << M.NumTriangles() << " triangles, "
                  << M.NumNonManifoldEdges() << " non-manifold edges" << std::endl;
        CHECK(Bad == 0, Name << ": " << Bad << " adjacency inconsistencies");
    }
}


// Approximate methods must stay close to exact geodesics
void TestGeodesics()
{
    for (const char* Name : { "icosphere.obj", "bird.obj" })
    {
        ifs::Mesh M(Sample(Name));
        const int Src = M.NumTriangles() / 3;

        auto T0 = std::chrono::steady_clock::now();
        ifs::GeodesicSolver Exact(M, ifs::GeodesicMethod::EXACT);
        Eigen::VectorXd De;
        Eigen::MatrixXd Ge;
        Exact.Solve(Src, De, Ge);
        double TExact = Seconds(T0);

        // Direction propagation alone, fed with exact distances
        {
            Eigen::MatrixXd Gp;
            ifs::PropagateLogMapDirections(M, Src, De, Gp);
            double Scale = De.maxCoeff();
            std::vector<double> AngErr;
            for (int v = 0; v < M.NumVertices(); ++v)
            {
                if (De[v] < 0.05 * Scale || De[v] >= 0.8 * Scale)
                    continue;
                double c = std::max(-1.0, std::min(1.0, Gp.row(v).dot(Ge.row(v))));
                AngErr.push_back(std::acos(c) * 180.0 / ifs::PI);
            }
            std::cout << "  " << Name << " propagation from exact distances: dir. err median "
                      << Percentile(AngErr, 0.5) << " deg, p90 " << Percentile(AngErr, 0.9) << " deg" << std::endl;
        }

        for (ifs::GeodesicMethod Method : { ifs::GeodesicMethod::FAST_MARCHING, ifs::GeodesicMethod::HEAT })
        {
            T0 = std::chrono::steady_clock::now();
            ifs::GeodesicSolver Solver(M, Method);
            double TSetup = Seconds(T0);
            T0 = std::chrono::steady_clock::now();
            Eigen::VectorXd D;
            Eigen::MatrixXd G;
            Solver.Solve(Src, D, G);
            double TSolve = Seconds(T0);

            // Errors relative to the diameter-ish scale, ignoring the immediate source
            // neighborhood where relative errors are meaningless
            double Scale = De.maxCoeff();
            std::vector<double> DistErr, AngErr;
            for (int v = 0; v < M.NumVertices(); ++v)
            {
                if (De[v] < 0.05 * Scale)
                    continue;
                DistErr.push_back(std::abs(D[v] - De[v]) / Scale);
                // Directions are unreliable close to the cut locus; skip the farthest band
                if (De[v] < 0.8 * Scale)
                {
                    double c = std::max(-1.0, std::min(1.0, G.row(v).dot(Ge.row(v))));
                    AngErr.push_back(std::acos(c) * 180.0 / ifs::PI);
                }
            }
            double MeanDist = 0.0;
            for (double e : DistErr)
                MeanDist += e;
            MeanDist /= std::max<size_t>(1, DistErr.size());
            double MedAng = Percentile(AngErr, 0.5);
            double P90Ang = Percentile(AngErr, 0.9);

            std::cout << "  " << Name << " " << ifs::ToString(Method)
                      << ": mean dist. err " << 100 * MeanDist << "% of max, "
                      << "dir. err median " << MedAng << " deg, p90 " << P90Ang << " deg; "
                      << "time " << TSetup << " s setup + " << TSolve << " s solve "
                      << "(exact " << TExact << " s)" << std::endl;
            CHECK(MeanDist < 0.03, Name << " " << ifs::ToString(Method) << ": distance error too large");
            CHECK(MedAng < 5.0, Name << " " << ifs::ToString(Method) << ": median direction error too large");
            CHECK(P90Ang < 15.0, Name << " " << ifs::ToString(Method) << ": p90 direction error too large");
        }
    }
}


// Moving toward an attractor by d must reduce its distance by (about) d
void TestWalk()
{
    ifs::Mesh M(Sample("icosphere.obj"));
    for (ifs::GeodesicMethod Method : { ifs::GeodesicMethod::EXACT, ifs::GeodesicMethod::FAST_MARCHING })
    {
        ifs::GeodesicSolver Solver(M, Method);
        ifs::ExpMapUV Map(Solver, 0);
        std::cout << "  " << ifs::ToString(Method) << ": " << Map.NumInvalidTriangles()
                  << " folded triangles in the log map" << std::endl;

        std::vector<double> Errs;
        int Irregular = 0;
        unsigned int State = 12345u;
        const int N = 2000;
        for (int i = 0; i < N; ++i)
        {
            State = ifs::RandHash(State);
            int t = State % M.NumTriangles();
            State = ifs::RandHash(State);
            double a = (State % 1000) / 1000.0;
            State = ifs::RandHash(State);
            double b = (State % 1000) / 1000.0 * (1.0 - a);
            ifs::Particle P(t, Eigen::Vector3d{ a, b, 1.0 - a - b });
            double D0 = Map.GetDistance(P.GetTriangle(), P.Position());
            double Step = 0.5 * D0;
            ifs::MoveStatus S = P.Move(Step, Map);
            if (S != ifs::MoveStatus::OK)
                ++Irregular;
            CHECK(ValidPosition(P, M), "invalid position after a walk");
            double D1 = Map.GetDistance(P.GetTriangle(), P.Position());
            Errs.push_back(std::abs((D0 - D1) - Step) / std::max(1e-12, D0));
        }
        double Med = Percentile(Errs, 0.5);
        double P95 = Percentile(Errs, 0.95);
        std::cout << "  " << ifs::ToString(Method) << ": relative error of traveled distance median "
                  << Med << ", p95 " << P95 << ", irregular moves " << Irregular << '/' << N << std::endl;
        CHECK(Med < 0.01, "walk distance median error too large");
        CHECK(P95 < 0.05, "walk distance p95 error too large");
        CHECK(Irregular <= N / 100, "too many irregular moves");
    }

    // Placement along fixed directions: attractors at the same distance from the source
    ifs::GeodesicSolver Solver(M, ifs::GeodesicMethod::EXACT);
    ifs::ExpMapUV Src(Solver, 100);
    for (int i = 0; i < 8; ++i)
    {
        double a = 2.0 * ifs::PI * i / 8.0;
        ifs::Particle P(100, M);
        ifs::MoveStatus S = P.Move(Eigen::Vector2d{ std::cos(a), std::sin(a) }, 0.5, Src);
        double D = Src.GetDistance(P.GetTriangle(), P.Position());
        CHECK(S == ifs::MoveStatus::OK, "placement walk did not complete");
        CHECK(std::abs(D - 0.5) < 0.02, "placement walk reached distance " << D << " instead of 0.5");
    }
}


// Full simulations on every sample: no crash, valid positions, (almost) no irregular moves
void TestTraversal()
{
    struct Case { const char* Mesh; int Src; int NAttr; double Scale; double Attr; ifs::GeodesicMethod Method; };
    const std::vector<Case> Cases = {
        { "bird.obj",      140,   4, 1.0, 0.5,   ifs::GeodesicMethod::EXACT },
        { "bird.obj",      140,   4, 1.0, 0.5,   ifs::GeodesicMethod::HEAT },
        { "icosphere.obj", 4877,  3, 1.0, 0.5,   ifs::GeodesicMethod::FAST_MARCHING },
        { "pocket.obj",    12524, 5, 2.0, 0.382, ifs::GeodesicMethod::FAST_MARCHING },
        { "cats.obj",      21985, 3, 5.0, 0.5,   ifs::GeodesicMethod::HEAT },
    };
    for (const Case& C : Cases)
    {
        ifs::Mesh M(Sample(C.Mesh));
        auto T0 = std::chrono::steady_clock::now();
        ifs::IFS3D Sys(M, C.Src, C.NAttr, C.Scale, C.Attr, C.Method);
        double TSys = Seconds(T0);
        const int N = 20000, K = 50;
        ifs::Simulation3D Sim(Sys, N, ifs::SimulationType::NO_DUPLICATE);
        T0 = std::chrono::steady_clock::now();
        Sim.ApplySteps(K);
        double TSim = Seconds(T0);

        int Invalid = 0;
        for (int i = 0; i < Sim.NumParticles(); ++i)
            if (!ValidPosition(Sim.GetParticle(i), M))
                ++Invalid;
        long long Irr = Sim.NumIrregularMoves();
        double Frac = (double)Irr / ((double)N * K);
        std::cout << "  " << C.Mesh << " (" << ifs::ToString(C.Method) << "): maps " << TSys
                  << " s, " << N << "x" << K << " steps " << TSim << " s, irregular moves "
                  << Irr << " (" << 100 * Frac << "%)" << std::endl;
        CHECK(Invalid == 0, C.Mesh << ": " << Invalid << " particles in invalid positions");
        CHECK(Frac < 1e-3, C.Mesh << ": too many irregular moves");
    }
}


void TestImage()
{
    namespace fs = std::filesystem;
    fs::path Out = fs::temp_directory_path() / "ifs_test_image.png";
    {
        ifs::Image A(64, 32, 4);
        A.SetPixel(3, 4, 10, 20, 30, 40);
        ifs::Image B = A;      // copy
        ifs::Image C(8, 8, 1);
        C = B;                 // copy assignment (used to leak)
        C = std::move(B);      // move assignment (used to leak)
        unsigned char r, g, b, a;
        C.GetPixel(3, 4, r, g, b, a);
        CHECK(r == 10 && g == 20 && b == 30 && a == 40, "pixel round trip");
        C.GetPixel(0, 0, r, g, b, a);
        CHECK(a == 255, "alpha must be initialized to opaque");
        CHECK(C.Export(Out.string()), "PNG export");
    }
    ifs::Image D(Out.string());
    CHECK(D.GetWidth() == 64 && D.GetHeight() == 32 && D.GetNumChannels() == 4, "PNG import");
    std::error_code ec;
    fs::remove(Out, ec);
}

// Configuration files: samples parse, save/load round trip, placement options
void TestConfig()
{
    namespace fs = std::filesystem;
    for (const auto& Entry : fs::directory_iterator(fs::path(IFS_SAMPLES_DIR) / "3d"))
    {
        if (Entry.path().extension() != ".json")
            continue;
        try
        {
            ifs::Config3D C = ifs::Config3D::Load(Entry.path().string());
            CHECK(fs::exists(fs::u8path(C.InputMeshResolved)),
                  Entry.path().filename().string() << ": mesh path must resolve relative to the config");
            CHECK(!C.ManualAttractors(), Entry.path().filename().string() << ": automatic placement");
        }
        catch (const std::exception& e)
        {
            CHECK(false, Entry.path().filename().string() << ": " << e.what());
        }
    }

    ifs::Config3D A;
    A.InputMesh = "mesh.obj";
    A.NumParticles = 1234;
    A.NumIterations = 56;
    A.SourceTri = 7;
    A.NumAttractors = 5;
    A.PatternScale = 2.5;
    A.StartAngle = 36.0;
    A.AttractionFactor = 0.382;
    A.SimType = ifs::SimulationType::AVOID_OPPOSITE;
    A.Method = ifs::GeodesicMethod::HEAT;
    A.HeatTimeScale = 2.0;
    A.AccumulateFrom = 10;
    A.Seed = 3;
    A.OutputFiles = { "a.png", "b.png" };
    A.OutputResolutions = { 512, 1024 };
    ifs::Config3D B = ifs::Config3D::FromJSONString(A.ToJSONString(), "");
    CHECK(B.InputMesh == A.InputMesh && B.NumParticles == A.NumParticles && B.NumIterations == A.NumIterations &&
          B.SourceTri == A.SourceTri && B.NumAttractors == A.NumAttractors && B.PatternScale == A.PatternScale &&
          B.StartAngle == A.StartAngle && B.AttractionFactor == A.AttractionFactor && B.SimType == A.SimType &&
          B.Method == A.Method && B.HeatTimeScale == A.HeatTimeScale && B.AccumulateFrom == A.AccumulateFrom &&
          B.Seed == A.Seed && B.OutputFiles == A.OutputFiles && B.OutputResolutions == A.OutputResolutions &&
          !B.ManualAttractors(),
          "automatic configuration round trip");

    A.Attractors = { 3, 1, 4 };
    A.SourceTri = -1;
    B = ifs::Config3D::FromJSONString(A.ToJSONString(), "");
    CHECK(B.Attractors == A.Attractors && B.SourceTri == -1, "manual configuration round trip");

    bool Threw = false;
    try { ifs::Config3D::FromJSONString("{\"input_mesh\": \"m.obj\", \"num_parts\": 10}", ""); }
    catch (const std::exception&) { Threw = true; }
    CHECK(Threw, "missing required fields must be reported");
    ifs::Config3D Lax = ifs::Config3D::FromJSONString("{\"num_parts\": 10}", "", false);
    CHECK(Lax.NumParticles == 10 && Lax.OutputFiles.empty(), "non-strict loading keeps defaults");

    // Placement: rotating by a full sector gives the same attractors, shifted by one
    ifs::Mesh M(Sample("pocket.obj"));
    ifs::GeodesicSolver Solver(M, ifs::GeodesicMethod::FAST_MARCHING);
    ifs::ExpMapUV Src(Solver, 12524);
    auto P0 = ifs::IFS3D::PlaceAttractors(Src, 5, 2.0, 0.0);
    auto P1 = ifs::IFS3D::PlaceAttractors(Src, 5, 2.0, 2.0 * ifs::PI / 5.0);
    double MaxErr = 0.0;
    for (int i = 0; i < 5; ++i)
        MaxErr = std::max(MaxErr, (P0[(i + 1) % 5].Position3D(M) - P1[i].Position3D(M)).norm());
    CHECK(MaxErr < 1e-6 * M.MeanEdgeLength() + 1e-9, "start angle of one sector must shift the attractors");
    auto P2 = ifs::IFS3D::PlaceAttractors(Src, 5, 2.0, 0.3);
    CHECK((P2[0].Position3D(M) - P0[0].Position3D(M)).norm() > 0.1 * M.MeanEdgeLength(),
          "a different start angle must move the attractors");

    // Manual attractors and precomputed maps
    ifs::IFS3D Manual(M, std::vector<int>{ 100, 2000, 12524 }, 0.5, ifs::GeodesicMethod::FAST_MARCHING);
    CHECK(Manual.NumAttractors() == 3 && Manual.GetSource() == 100, "manual attractors start at the first one");
    ifs::IFS3D FromMaps(M, ifs::IFS3D::ComputeMaps(Solver, { 5, 6 }), 0.5, 42);
    CHECK(FromMaps.NumAttractors() == 2 && FromMaps.GetSource() == 42 && FromMaps.GetAttractor(1).GetSource() == 6,
          "attractors from precomputed maps");
    ifs::Simulation3D Sim(Manual, 1000, ifs::SimulationType::REGULAR, 0);
    Sim.ApplySteps(20);
    CHECK(Sim.NumIrregularMoves() == 0, "simulation with manual attractors");
}

// Meshes without UVs and point cloud export
void TestPointCloud()
{
    namespace fs = std::filesystem;
    ifs::Mesh Full(Sample("bird.obj"));
    CHECK(Full.HasUV(), "the sample mesh has UVs");
    ifs::Mesh M(Full.Vertices(), Full.Triangles());
    CHECK(!M.HasUV(), "a mesh built from vertices and triangles has no UVs");

    ifs::IFS3D Sys(M, 140, 4, 1.0, 0.5, ifs::GeodesicMethod::FAST_MARCHING);
    ifs::Simulation3D Sim(Sys, 500, ifs::SimulationType::REGULAR, 0);
    Sim.ApplySteps(20);
    CHECK(Sim.NumIrregularMoves() == 0, "simulation on a mesh without UVs");
    bool Threw = false;
    try { ifs::TextureAccumulator Acc(M, { 64 }); }
    catch (const std::exception&) { Threw = true; }
    CHECK(Threw, "baking textures without UVs must be reported");

    const Eigen::MatrixXd P = Sim.GetPositions();
    for (const char* Ext : { ".ply", ".obj", ".xyz" })
    {
        fs::path Out = fs::temp_directory_path() / (std::string("ifs_test_points") + Ext);
        ifs::ExportPointCloud(Out.string(), Sim);
        std::ifstream In(Out, std::ios::binary);
        std::stringstream ss;
        ss << In.rdbuf();
        const std::string S = ss.str();
        In.close();
        if (std::string(Ext) == ".ply")
        {
            const std::string End = "end_header\n";
            size_t h = S.find(End);
            CHECK(h != std::string::npos && S.find("element vertex 500\n") != std::string::npos, "PLY header");
            CHECK(h != std::string::npos && S.size() - (h + End.size()) == 500u * 28u, "PLY payload size");
            if (h != std::string::npos && S.size() >= h + End.size() + 28)
            {
                float xyz[3];
                int32_t Face;
                std::memcpy(xyz, S.data() + h + End.size(), 12);
                std::memcpy(&Face, S.data() + h + End.size() + 12, 4);
                CHECK(std::abs(xyz[0] - P(0, 0)) < 1e-4 && std::abs(xyz[2] - P(0, 2)) < 1e-4 &&
                      Face == Sim.GetParticle(0).GetTriangle(), "PLY first point");
            }
        }
        else
        {
            std::istringstream Lines(S);
            std::string Line;
            int Count = 0;
            double x = 0, y = 0, z = 0;
            while (std::getline(Lines, Line))
            {
                if (Line.empty())
                    continue;
                std::istringstream L(Line);
                if (std::string(Ext) == ".obj")
                {
                    std::string Tag;
                    L >> Tag;
                    CHECK(Tag == "v", "OBJ vertex tag");
                }
                if (Count == 0)
                    L >> x >> y >> z;
                ++Count;
            }
            CHECK(Count == 500, Ext << " point count");
            CHECK(std::abs(x - P(0, 0)) < 1e-6 && std::abs(y - P(0, 1)) < 1e-6 && std::abs(z - P(0, 2)) < 1e-6,
                  Ext << " first point");
        }
        std::error_code ec;
        fs::remove(Out, ec);
    }
    Threw = false;
    try { ifs::ExportPointCloud((fs::temp_directory_path() / "ifs_points.png").string(), Sim); }
    catch (const std::exception&) { Threw = true; }
    CHECK(Threw, "unsupported point cloud formats must be reported");

    // Configurations may ask only for the point cloud
    ifs::Config3D C = ifs::Config3D::FromJSONString(
        "{\"input_mesh\": \"m.obj\", \"num_parts\": 10, \"num_iters\": 5, \"source_tri\": 0, "
        "\"output_points\": \"p.ply\"}", "");
    CHECK(C.OutputFiles.empty() && C.OutputResolutions.empty() && C.OutputPoints == "p.ply", "points-only configuration");
    ifs::Config3D D = ifs::Config3D::FromJSONString(C.ToJSONString(), "");
    CHECK(D.OutputPoints == "p.ply" && D.OutputFiles.empty(), "points-only configuration round trip");
    Threw = false;
    try { ifs::Config3D::FromJSONString("{\"input_mesh\": \"m.obj\", \"num_parts\": 10, \"num_iters\": 5, \"source_tri\": 0}", ""); }
    catch (const std::exception&) { Threw = true; }
    CHECK(Threw, "a configuration without outputs must be reported");
}

// The OpenCL backend reproduces the CPU simulation (same random choices) and textures
void TestGPU()
{
    // Backend selection works with or without OpenCL
    CHECK(ifs::ParseBackend("GPU") == ifs::Backend::OPENCL && ifs::ParseBackend("auto") == ifs::Backend::AUTO,
          "backend names");
    CHECK(ifs::gpu::Resolve(ifs::Backend::CPU) == ifs::Backend::CPU, "the CPU backend is always available");
    ifs::Backend Auto = ifs::gpu::Resolve(ifs::Backend::AUTO);
    CHECK(Auto == ifs::Backend::CPU || Auto == ifs::Backend::OPENCL, "automatic backend selection");
    bool Available = true;
    try { ifs::gpu::Resolve(ifs::Backend::OPENCL); }
    catch (const std::exception& e)
    {
        Available = false;
        std::cout << "  OpenCL unavailable (" << e.what() << "): GPU checks skipped." << std::endl;
    }
    if (!Available)
        return;
    std::cout << "  device: " << ifs::gpu::DeviceDescription() << std::endl;

    // 3D: every simulation type, with textures and host reads interleaved with device steps
    ifs::Mesh M(Sample("pocket.obj"));
    ifs::IFS3D Sys4(M, 12524, 4, 2.0, 0.382, ifs::GeodesicMethod::FAST_MARCHING);
    ifs::IFS3D Sys5(M, 12524, 5, 2.0, 0.382, ifs::GeodesicMethod::FAST_MARCHING);
    const ifs::SimulationType Types[] = { ifs::SimulationType::REGULAR, ifs::SimulationType::NO_DUPLICATE,
                                          ifs::SimulationType::AVOID_NEIGHBOR, ifs::SimulationType::AVOID_OPPOSITE };
    const int N = 20000;
    for (ifs::SimulationType T : Types)
    {
        const ifs::IFS3D& Sys = (T == ifs::SimulationType::AVOID_OPPOSITE) ? Sys4 : Sys5;
        ifs::Simulation3D Cpu(Sys, N, T, 7, ifs::Backend::CPU);
        ifs::Simulation3D Gpu(Sys, N, T, 7, ifs::Backend::OPENCL);
        CHECK(Gpu.GetBackend() == ifs::Backend::OPENCL, "explicit OpenCL backend");
        ifs::TextureAccumulator AccC(M, { 256, 1024 }), AccG(M, { 256, 1024 });
        auto T0 = std::chrono::steady_clock::now();
        Cpu.ApplySteps(10);
        double TC = Seconds(T0);
        T0 = std::chrono::steady_clock::now();
        Gpu.ApplySteps(10);
        (void)Gpu.GetParticle(0);                           // forces a download
        double TG = Seconds(T0);
        for (int k = 0; k < 30; ++k)
        {
            Cpu.ApplyStep();
            Gpu.ApplyStep();
            AccC.Splat(Cpu);
            AccG.Splat(Gpu);
            if (k == 10)
            {
                // Clearing and reading in the middle keeps both copies consistent
                AccC.Clear();
                AccG.Clear();
                (void)AccG.GetBuffer(0);
            }
        }
        ifs::TextureAccumulator Copy = AccG;                // host copy of device textures

        double MaxErr = 0.0;
        int DiffTri = 0;
        for (int i = 0; i < N; ++i)
        {
            const ifs::Particle& A = Cpu.GetParticle(i);
            const ifs::Particle& B = Gpu.GetParticle(i);
            if (A.GetTriangle() != B.GetTriangle())
                ++DiffTri;
            else
                MaxErr = std::max(MaxErr, (A.Position() - B.Position()).cwiseAbs().maxCoeff());
        }
        long long DiffPix = 0;
        for (size_t r = 0; r < AccC.NumTextures(); ++r)
            for (size_t p = 0; p < AccC.GetBuffer(r).size(); ++p)
                DiffPix += (AccC.GetBuffer(r)[p] != AccG.GetBuffer(r)[p]) + (Copy.GetBuffer(r)[p] != AccG.GetBuffer(r)[p]);
        const double PosErr = (Cpu.GetPositions() - Gpu.GetPositions()).cwiseAbs().maxCoeff();
        std::cout << "  " << ifs::ToString(T) << ": " << DiffTri << " particles on other triangles, max bary error "
                  << MaxErr << ", " << DiffPix << " different pixels; 10 steps CPU " << TC << " s, GPU " << TG
                  << " s" << std::endl;
        // Rounding may only matter for a handful of particles exactly on an edge
        CHECK(DiffTri <= N / 1000, ifs::ToString(T) << ": GPU and CPU particles diverge");
        CHECK(MaxErr < 1e-9, ifs::ToString(T) << ": GPU and CPU positions differ");
        CHECK(PosErr < 1e-6 || DiffTri > 0, ifs::ToString(T) << ": GPU and CPU positions in space differ");
        CHECK(DiffPix <= 2LL * DiffTri * 4, ifs::ToString(T) << ": GPU and CPU textures differ");
        CHECK(Cpu.GetMoveStats() == Gpu.GetMoveStats() || DiffTri > 0, ifs::ToString(T) << ": movement statistics differ");
        CHECK(Gpu.NumStepsApplied() == 40, "step counter");

        // A copy continues on the CPU from the current state
        ifs::Simulation3D Cont(Gpu);
        CHECK(Cont.GetBackend() == ifs::Backend::CPU, "copies run on the CPU");
        Cont.ApplyStep();
        Gpu.ApplyStep();
        int Same = 0;
        for (int i = 0; i < N; ++i)
            Same += Cont.GetParticle(i).GetTriangle() == Gpu.GetParticle(i).GetTriangle();
        CHECK(Same >= N - N / 1000, "a CPU copy continues the GPU simulation");
    }

    // 2D
    Eigen::MatrixXd Disp(5, 2);
    for (int a = 0; a < 5; ++a)
        Disp.row(a) << std::cos(2 * ifs::PI * a / 5), std::sin(2 * ifs::PI * a / 5);
    ifs::IFS2D Sys2(Disp, 0.5);
    for (ifs::SimulationType T : { ifs::SimulationType::REGULAR, ifs::SimulationType::NO_DUPLICATE,
                                   ifs::SimulationType::AVOID_NEIGHBOR })
    {
        ifs::Simulation2D Cpu(Sys2, 50000, T, 0, ifs::Backend::CPU);
        ifs::Simulation2D Gpu(Sys2, 50000, T, 0, ifs::Backend::OPENCL);
        Cpu.ApplySteps(20);
        Gpu.ApplySteps(20);
        (void)Gpu.GetPositions();
        Cpu.ApplySteps(20);
        Gpu.ApplySteps(20);
        const double Err = (Cpu.GetPositions() - Gpu.GetPositions()).cwiseAbs().maxCoeff();
        CHECK(Err < 1e-12, "2D " << ifs::ToString(T) << ": GPU and CPU positions differ by " << Err);
        CHECK(Cpu.AsImage(128).GetWidth() == Gpu.AsImage(128).GetWidth(), "2D image from a GPU simulation");
    }
}

} // anonymous namespace


int main(int argc, char** argv)
{
    const std::map<std::string, std::function<void()>> Tests = {
        { "mesh", TestMesh },
        { "geodesics", TestGeodesics },
        { "walk", TestWalk },
        { "traversal", TestTraversal },
        { "image", TestImage },
        { "config", TestConfig },
        { "points", TestPointCloud },
        { "gpu", TestGPU },
    };
    std::string Which = argc > 1 ? argv[1] : "all";
    bool Ran = false;
    for (const auto& [Name, Fn] : Tests)
    {
        if (Which != "all" && Which != Name)
            continue;
        Ran = true;
        std::cout << "[" << Name << "]" << std::endl;
        try
        {
            Fn();
        }
        catch (const std::exception& e)
        {
            ++g_Failures;
            std::cerr << "  FAILED with exception: " << e.what() << std::endl;
        }
    }
    if (!Ran)
    {
        std::cerr << "Unknown test " << Which << std::endl;
        return 2;
    }
    std::cout << (g_Failures == 0 ? "All checks passed." : "Some checks FAILED.") << std::endl;
    return g_Failures == 0 ? 0 : 1;
}
