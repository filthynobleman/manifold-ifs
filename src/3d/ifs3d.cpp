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
#include <ifs/3d/particle.hpp>

#include <ifs/utils/utils.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>


ifs::IFS3D::IFS3D(const ifs::Mesh &M,
                  int Source,
                  int NumAttractors,
                  double Scale,
                  double AttrFac,
                  ifs::GeodesicMethod Method,
                  double HeatTimeScale)
    : m_Mesh(M), m_Source(Source), m_Attract(AttrFac)
{
    if (Source < 0 || Source >= M.NumTriangles())
        throw std::out_of_range("Source triangle " + std::to_string(Source) + " is out of range [0, " +
                                std::to_string(M.NumTriangles()) + ").");
    if (NumAttractors < 1)
        throw std::invalid_argument("At least one attractor is required.");

    // Factorizations (if any) are shared among all the maps
    ifs::GeodesicSolver Solver(M, Method, HeatTimeScale);

    // Place the attractors by walking straight lines in the source's log map
    ifs::ExpMapUV SrcMap(Solver, Source);
    std::vector<int> AttrFaces(NumAttractors);
    for (int i = 0; i < NumAttractors; ++i)
    {
        double t = (2.0 * ifs::PI * i) / NumAttractors;
        Eigen::Vector2d Dir{ std::cos(t), std::sin(t) };
        ifs::Particle Pi(Source, M);
        ifs::MoveStatus Status = Pi.Move(Dir, Scale, SrcMap);
        if (Status != ifs::MoveStatus::OK)
            std::cerr << "Warning: placement of attractor " << i << " ended early ("
                      << ifs::ToString(Status) << ")." << std::endl;
        AttrFaces[i] = Pi.GetTriangle();
    }

    // Maps are independent: compute them in parallel
    std::vector<Eigen::VectorXd> Dists(NumAttractors);
    std::vector<Eigen::MatrixXd> Dirs(NumAttractors);
    std::vector<std::string> Errors(NumAttractors);
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < NumAttractors; ++i)
    {
        try
        {
            Solver.Solve(AttrFaces[i], Dists[i], Dirs[i]);
        }
        catch (const std::exception& e)
        {
            // Exceptions must not escape an OpenMP region
            Errors[i] = e.what();
        }
    }
    for (int i = 0; i < NumAttractors; ++i)
        if (!Errors[i].empty())
            throw std::runtime_error("Cannot compute the map of attractor " + std::to_string(i) + ": " + Errors[i]);

    m_Attractors.reserve(NumAttractors);
    for (int i = 0; i < NumAttractors; ++i)
        m_Attractors.emplace_back(M, AttrFaces[i], std::move(Dists[i]), std::move(Dirs[i]));
}
