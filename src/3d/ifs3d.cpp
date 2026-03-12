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
#include <ifs/utils/io.hpp>
#include <ifs/utils/exact_geodesic.h>

// #include <igl/exact_geodesic.h>
#include <igl/grad.h>
#include <igl/doublearea.h>
#include <igl/writeOFF.h>


ifs::IFS3D::IFS3D(const ifs::Mesh &M, 
                  int Source,
                  int NumAttractors,
                  double Scale)
    : m_Mesh(M), m_Source(Source)
{
    ifs::ExpMapUV SrcMap(M, Source);
    Eigen::VectorXi AttrFaces(NumAttractors);
    Eigen::MatrixXd ROU(NumAttractors, 2);
    for (int i = 0; i < ROU.rows(); ++i)
    {
        double t = (2.0 * M_PI * i) / ROU.rows();
        ROU(i, 0) = std::cos(t);
        ROU(i, 1) = std::sin(t);
        ifs::Particle Pi(Source, M);
        Pi.Move(ROU.row(i), Scale, SrcMap);
        AttrFaces[i] = Pi.GetTriangle();
    }

    m_Attractors.reserve(AttrFaces.rows());
    for (int i = 0; i < AttrFaces.rows(); ++i)
        m_Attractors.emplace_back(M, AttrFaces[i]);
    m_Attract = 1.0 / 3.0;
    if (NumAttractors <= 3)
        m_Attract = 0.5;


    // m_Attractors.reserve(Attractors.rows());
    // for (int i = 0; i < Attractors.rows(); ++i)
    //     m_Attractors.emplace_back(M, Attractors[i]);
    // m_Attract = 1.0 / 3.0;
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