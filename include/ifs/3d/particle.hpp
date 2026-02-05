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

    // Position in barycentric coordinates
    Eigen::Vector3d m_Pos;

    // Local reference frame for directions
    Eigen::Matrix3d m_LRF;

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
    const Eigen::Matrix3d& LocalReferenceFrame() const;

    double MoveUntilEdge(const Eigen::Vector3d& Dir,
                         double Distance,
                         const ifs::Mesh& M);
    void Move(const Eigen::Vector3d& Dir,
              double Distance,
              const ifs::Mesh& M);
};



} // namespace ifs
