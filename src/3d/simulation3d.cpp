/**
 * @file        simulation3d.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-04
 */
#include <ifs/3d/simulation3d.hpp>

#include <ifs/utils/utils.hpp>


ifs::Simulation3D::Simulation3D(const ifs::IFS3D &Sys, 
                                int NumParticles,
                                int Seed)
    : m_Sys(Sys)
{
    std::vector<Eigen::Vector2d> Dirs;
    Dirs.resize(Sys.NumDisplacers());
    for (int i = 0; i < Sys.NumDisplacers(); ++i)
        Dirs[i] = Sys.GetDirection(i);
    
    m_Parts.reserve(NumParticles);
    Eigen::Vector2d Center{ 1.0 / 3.0, 1.0 / 3.0 };
    for (int i = 0; i < NumParticles; ++i)
        m_Parts.emplace_back(Sys.GetSource(), Center, Dirs);

    m_States.setLinSpaced(NumParticles, Seed, Seed + NumParticles - 1);
}

ifs::Simulation3D::Simulation3D(const ifs::Simulation3D &Sim)
    : m_Sys(Sim.m_Sys)
{
    m_Parts = Sim.m_Parts;
    m_States = Sim.m_States;
}

ifs::Simulation3D::Simulation3D(ifs::Simulation3D &&Sim)
    : m_Sys(Sim.m_Sys)
{
    m_Parts = std::move(Sim.m_Parts);
    m_States = std::move(Sim.m_States);
}

ifs::Simulation3D::~Simulation3D() { }

Eigen::MatrixXd ifs::Simulation3D::GetPositions() const
{
    Eigen::MatrixXd Pos;
    Pos.resize(m_Parts.size(), 3);
    #pragma omp parallel for
    for (int i = 0; i < m_Parts.size(); ++i)
        Pos.row(i) = m_Parts[i].Position3D(m_Sys.GetMesh());
    return Pos;
}

void ifs::Simulation3D::ApplyStep() { ApplySteps(1); }

#include <iostream>

void ifs::Simulation3D::ApplySteps(int NSteps)
{
    for (int k = 0; k < NSteps; ++k)
    {
        #pragma omp parallel for
        for (int i = 0; i < m_Parts.size(); ++i)
        {
            // Next random state
            m_States[i] = ifs::RandHash(m_States[i]);

            // Move in the selected random direction
            int Dir = m_States[i] % m_Sys.NumDisplacers();
            double Vel = m_Sys.GetVelocity(Dir);
            m_Parts[i].Move(Dir, Vel, m_Sys.GetMesh());

            // How much distance coming back?
            // Get geodesic distance from source by barycentric interpolation
            Eigen::Vector3i t = m_Sys.GetMesh().Triangle(m_Parts[i].GetTriangle());
            double d = 0.0;
            d += m_Parts[i].Position().x() * m_Sys.GetDistance(t[0]);
            d += m_Parts[i].Position().y() * m_Sys.GetDistance(t[1]);
            d += (1.0 - m_Parts[i].Position().sum()) * m_Sys.GetDistance(t[2]);
            d *= (1 - m_Sys.GetAttraction());

            // Move back towards the source
            while (d > 0)
            {
                if (m_Parts[i].GetTriangle() == m_Sys.GetSource())
                {
                    Eigen::Vector2d Grad2D = Eigen::Vector2d{ 1.0 / 3.0, 1.0 / 3.0} - m_Parts[i].Position();
                    m_Parts[i].MoveUntilEdge(Grad2D, d, m_Sys.GetMesh());
                    d = 0.0;
                }
                Eigen::Vector3d Grad = m_Sys.GetGradient(m_Parts[i].GetTriangle());
                Grad = (m_Sys.GetMesh().InvJacobian(m_Parts[i].GetTriangle()) * Grad).eval();
                Eigen::Vector2d Grad2D = Grad.segment<2>(0);
                d -= m_Parts[i].MoveUntilEdge(-Grad2D, d, m_Sys.GetMesh());
            }
        }
    }
}