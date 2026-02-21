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
#include <ifs/utils/io.hpp>
#include <ifs/utils/exact_geodesic.h>

// #include <igl/exact_geodesic.h>
#include <igl/grad.h>
#include <igl/doublearea.h>
#include <igl/writeOFF.h>


ifs::IFS3D::IFS3D(const ifs::Mesh &M, 
                  int Source,
                  const Eigen::VectorXi& Attractors)
    : m_Mesh(M), m_Source(Source)
{
    m_Attractors.reserve(Attractors.rows());
    for (int i = 0; i < Attractors.rows(); ++i)
        m_Attractors.emplace_back(M, Attractors[i]);
    m_Attract = 0.5;
}

ifs::IFS3D::IFS3D(const ifs::IFS3D &S)
    : m_Mesh(S.m_Mesh)
{
    m_Source = S.m_Source;
    m_Attract = S.m_Attract;
}

ifs::IFS3D::IFS3D(ifs::IFS3D &&S)
    : m_Mesh(S.m_Mesh)
{
    m_Source = std::move(S.m_Source);
    m_Attract = std::move(S.m_Attract);
}

ifs::IFS3D::~IFS3D() { }

const ifs::Mesh &ifs::IFS3D::GetMesh() const { return m_Mesh; }
int ifs::IFS3D::GetSource() const { return m_Source; }
double ifs::IFS3D::GetAttraction() const { return m_Attract; }
int ifs::IFS3D::NumAttractors() const { return m_Attractors.size(); }
const ifs::ExpMapUV& ifs::IFS3D::GetAttractor(int i) const { return m_Attractors[i]; }