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
    

class Particle
{
private:
    // Index of current triangles
    int m_Tri;

    // Position in barycentric coordinates
    Eigen::Vector3d m_Pos;

public:
    Particle(int TriIdx, 
             const ifs::Mesh& M);
    Particle(const ifs::Particle& P);
    Particle(ifs::Particle&& P);
    ifs::Particle& operator=(const ifs::Particle& P);
    ifs::Particle& operator=(ifs::Particle&& P);
    ~Particle();

    int GetTriangle() const;

    const Eigen::Vector3d& Position() const;
    Eigen::Vector3d Position3D(const ifs::Mesh& M) const;

    double MoveUntilEdge(double Distance,
                         const ifs::ExpMapUV& Map);
    void Move(double Distance,
              const ifs::ExpMapUV& Map);
    double MoveUntilEdge(const Eigen::Vector2d& Dir,
                         double Distance,
                         const ifs::ExpMapUV& Map);
    void Move(const Eigen::Vector2d& Dir,
              double Distance,
              const ifs::ExpMapUV& Map);
};



} // namespace ifs
