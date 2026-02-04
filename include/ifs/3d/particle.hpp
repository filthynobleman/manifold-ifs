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


namespace ifs
{
    

class Particle
{
private:
    // Index of current triangles
    int m_Tri;

    // 2D position of the particle inside triangle
    Eigen::Vector2d m_Pos;

    // 2D directions to carry
    std::vector<Eigen::Vector2d> m_Dirs;

public:
    Particle(int TriIdx, 
             const Eigen::Vector2d& Baryc,
             const std::vector<Eigen::Vector2d>& Directions);
    Particle(const ifs::Particle& P);
    Particle(ifs::Particle&& P);
    ifs::Particle& operator=(const ifs::Particle& P);
    ifs::Particle& operator=(ifs::Particle&& P);
    ~Particle();

    int GetTriangle() const;

    int NumDirections() const;
    const Eigen::Vector2d& Direction(int i) const;
    const Eigen::Vector2d& Position() const;
    Eigen::Vector3d Position3D(const ifs::Mesh& M) const;

    double MoveUntilEdge(const Eigen::Vector2d& Dir,
                         double Distance,
                         const ifs::Mesh& M);
    void Move(int Dir,
              double Distance,
              const ifs::Mesh& M);
};



} // namespace ifs
