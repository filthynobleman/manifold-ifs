/**
 * @file        ifs3d.cpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-04
 */
#include <ifs/3d/ifs3d.hpp>

#include <ifs/utils/utils.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>


namespace
{

void CheckTriangle(const ifs::Mesh& M, int Tri, const char* What)
{
    if (Tri < 0 || Tri >= M.NumTriangles())
        throw std::out_of_range(std::string(What) + " triangle " + std::to_string(Tri) + " is out of range [0, " +
                                std::to_string(M.NumTriangles()) + ").");
}

} // anonymous namespace


std::vector<ifs::Particle> ifs::IFS3D::PlaceAttractors(const ifs::ExpMapUV& SrcMap,
                                                       int NumAttractors,
                                                       double Scale,
                                                       double StartAngle,
                                                       std::vector<ifs::MoveStatus>* Status)
{
    std::vector<ifs::Particle> Res;
    Res.reserve(std::max(0, NumAttractors));
    if (Status != nullptr)
        Status->assign(std::max(0, NumAttractors), ifs::MoveStatus::OK);
    for (int i = 0; i < NumAttractors; ++i)
    {
        double t = StartAngle + (2.0 * ifs::PI * i) / NumAttractors;
        Eigen::Vector2d Dir{ std::cos(t), std::sin(t) };
        ifs::Particle Pi(SrcMap.GetSource(), SrcMap.GetMesh());
        ifs::MoveStatus S = Pi.Move(Dir, Scale, SrcMap);
        if (Status != nullptr)
            (*Status)[i] = S;
        Res.push_back(Pi);
    }
    return Res;
}


std::vector<ifs::ExpMapUV> ifs::IFS3D::ComputeMaps(const ifs::GeodesicSolver& Solver,
                                                   const std::vector<int>& Tris)
{
    const ifs::Mesh& M = Solver.GetMesh();
    const int N = (int)Tris.size();
    for (int i = 0; i < N; ++i)
        CheckTriangle(M, Tris[i], "Attractor");

    // Maps are independent: compute them in parallel
    std::vector<Eigen::VectorXd> Dists(N);
    std::vector<Eigen::MatrixXd> Dirs(N);
    std::vector<std::string> Errors(N);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < N; ++i)
    {
        try
        {
            Solver.Solve(Tris[i], Dists[i], Dirs[i]);
        }
        catch (const std::exception& e)
        {
            // Exceptions must not escape an OpenMP region
            Errors[i] = e.what();
        }
    }
    for (int i = 0; i < N; ++i)
        if (!Errors[i].empty())
            throw std::runtime_error("Cannot compute the map of triangle " + std::to_string(Tris[i]) + ": " + Errors[i]);

    std::vector<ifs::ExpMapUV> Maps;
    Maps.reserve(N);
    for (int i = 0; i < N; ++i)
        Maps.emplace_back(M, Tris[i], std::move(Dists[i]), std::move(Dirs[i]));
    return Maps;
}


ifs::IFS3D::IFS3D(const ifs::Mesh &M,
                  int Source,
                  int NumAttractors,
                  double Scale,
                  double AttrFac,
                  ifs::GeodesicMethod Method,
                  double HeatTimeScale,
                  double StartAngle)
    : m_Mesh(M), m_Source(Source), m_Attract(AttrFac)
{
    CheckTriangle(M, Source, "Source");
    if (NumAttractors < 1)
        throw std::invalid_argument("At least one attractor is required.");

    // Factorizations (if any) are shared among all the maps
    ifs::GeodesicSolver Solver(M, Method, HeatTimeScale);

    // Place the attractors by walking straight lines in the source's log map
    ifs::ExpMapUV SrcMap(Solver, Source);
    std::vector<ifs::MoveStatus> Status;
    std::vector<ifs::Particle> Pos = PlaceAttractors(SrcMap, NumAttractors, Scale, StartAngle, &Status);
    std::vector<int> AttrFaces(NumAttractors);
    for (int i = 0; i < NumAttractors; ++i)
    {
        if (Status[i] != ifs::MoveStatus::OK)
            std::cerr << "Warning: placement of attractor " << i << " ended early ("
                      << ifs::ToString(Status[i]) << ")." << std::endl;
        AttrFaces[i] = Pos[i].GetTriangle();
    }

    m_Attractors = ComputeMaps(Solver, AttrFaces);
}


ifs::IFS3D::IFS3D(const ifs::Mesh& M,
                  const std::vector<int>& AttractorTris,
                  double AttrFac,
                  ifs::GeodesicMethod Method,
                  double HeatTimeScale,
                  int Start)
    : m_Mesh(M), m_Source(Start), m_Attract(AttrFac)
{
    if (AttractorTris.empty())
        throw std::invalid_argument("At least one attractor is required.");
    ifs::GeodesicSolver Solver(M, Method, HeatTimeScale);
    m_Attractors = ComputeMaps(Solver, AttractorTris);
    if (m_Source < 0)
        m_Source = AttractorTris[0];
    CheckTriangle(M, m_Source, "Start");
}


ifs::IFS3D::IFS3D(const ifs::Mesh& M,
                  std::vector<ifs::ExpMapUV> Maps,
                  double AttrFac,
                  int Start)
    : m_Mesh(M), m_Source(Start), m_Attractors(std::move(Maps)), m_Attract(AttrFac)
{
    if (m_Attractors.empty())
        throw std::invalid_argument("At least one attractor is required.");
    for (const auto& A : m_Attractors)
        if (&A.GetMesh() != &M)
            throw std::invalid_argument("The attractor maps must be computed on the same mesh.");
    if (m_Source < 0)
        m_Source = m_Attractors[0].GetSource();
    CheckTriangle(M, m_Source, "Start");
}
