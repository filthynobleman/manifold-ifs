/**
 * @file        particle.hpp
 *
 * @brief
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-02-03
 */
#pragma once

#include <ifs/3d/mesh.hpp>
#include <ifs/3d/expuv.hpp>


namespace ifs
{

// Outcome of a particle movement. Every outcome leaves the particle in a valid
// position (a triangle and non-negative barycentric coordinates summing to one).
enum class MoveStatus
{
    // The whole distance has been traveled (or the target has been reached)
    OK,
    // The particle reached a boundary (or non-manifold) edge and stopped there
    BOUNDARY,
    // The direction field folds onto itself (the particle would bounce back and
    // forth across an edge forever): the particle stopped on the fold
    STUCK,
    // The direction field vanishes or cannot be evaluated: the particle stopped
    DEGENERATE,
    // Safety cap on the number of traversed triangles has been hit
    ITER_LIMIT
};

const char* ToString(MoveStatus Status);


class Particle
{
private:
    // Index of current triangles
    int m_Tri;

    // Position in barycentric coordinates
    Eigen::Vector3d m_Pos;

    MoveStatus Walk(const Eigen::Vector2d& Dir,
                    double Distance,
                    bool Radial,
                    const ifs::ExpMapUV& Map);
    void CrossEdge(int e, const ifs::Mesh& M);

public:
    Particle(int TriIdx,
             const ifs::Mesh& M);
    Particle(int TriIdx,
             const Eigen::Vector3d& Bary);
    // Exact state, without any normalization (e.g. copied back from a device)
    static Particle Raw(int TriIdx, const Eigen::Vector3d& Bary)
    {
        Particle P(TriIdx, Bary);
        P.m_Pos = Bary;
        return P;
    }
    Particle(const ifs::Particle& P) = default;
    Particle(ifs::Particle&& P) = default;
    ifs::Particle& operator=(const ifs::Particle& P) = default;
    ifs::Particle& operator=(ifs::Particle&& P) = default;
    ~Particle() = default;

    int GetTriangle() const { return m_Tri; }

    const Eigen::Vector3d& Position() const { return m_Pos; }
    Eigen::Vector3d Position3D(const ifs::Mesh& M) const { return M.Jacobian(m_Tri) * m_Pos; }

    // Moves toward the center of the map by the given (geodesic) distance, following
    // the straight radial line in the map's log coordinates.
    MoveStatus Move(double Distance,
                    const ifs::ExpMapUV& Map);
    // Moves along a fixed direction of the map's log coordinates.
    MoveStatus Move(const Eigen::Vector2d& Dir,
                    double Distance,
                    const ifs::ExpMapUV& Map);
};



} // namespace ifs
