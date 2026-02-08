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
    m_Parts.reserve(NumParticles);
    for (int i = 0; i < NumParticles; ++i)
        m_Parts.emplace_back(Sys.GetSource(), m_Sys.GetMesh());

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
        std::cout << k << std::endl;
        // #pragma omp parallel for
        for (int i = 0; i < m_Parts.size(); ++i)
        {
            // Next random state
            m_States[i] = ifs::RandHash(m_States[i]);

            // Move in the selected random direction
            int Dir = m_States[i] % m_Sys.NumDisplacers();
            double Vel = m_Sys.GetVelocity(Dir);
            m_Parts[i].Move(m_Sys.GetDirection(Dir).normalized(), Vel, m_Sys.GetMesh());

            // // How much distance coming back?
            // // Get geodesic distance from source by barycentric interpolation
            // Eigen::Vector3i t = m_Sys.GetMesh().Triangle(m_Parts[i].GetTriangle());
            // double d = 0.0;
            // d += m_Parts[i].Position().x() * m_Sys.GetDistance(t[1]);
            // d += m_Parts[i].Position().y() * m_Sys.GetDistance(t[2]);
            // d += (1.0 - m_Parts[i].Position().sum()) * m_Sys.GetDistance(t[0]);
            // d *= (1 - m_Sys.GetAttraction());

            // // Move back towards the source
            // while (d > 0)
            // {
            //     // If we are on the triangle, gradient is trivial
            //     if (m_Parts[i].GetTriangle() == m_Sys.GetSource())
            //     {
            //         Eigen::Vector3d Grad2D = Eigen::Vector3d{ 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0} - m_Parts[i].Position();
            //         Grad2D = (m_Parts[i].LocalReferenceFrame().inverse() * (m_Sys.GetMesh().InvJacobian(m_Sys.GetSource()) * Grad2D)).eval();
            //         m_Parts[i].MoveUntilEdge(Grad2D.normalized(), d, m_Sys.GetMesh());
            //         d = 0.0;
            //     }
            //     // Barycentric interpolation of gradient at the point
            //     t = m_Sys.GetMesh().Triangle(m_Parts[i].GetTriangle());
            //     Eigen::Vector3d g0 = m_Sys.GetGradient(t[0]);
            //     Eigen::Vector3d g1 = m_Sys.GetGradient(t[1]);
            //     Eigen::Vector3d g2 = m_Sys.GetGradient(t[2]);
            //     Eigen::Vector3d bl{ 1 - m_Parts[i].Position().sum(), 
            //                         m_Parts[i].Position().x(), 
            //                         m_Parts[i].Position().y() };
            //     Eigen::Vector3d Grad = bl[0] * g0 + bl[1] * g1 + bl[2] * g2;
            //     // Polar projection of the triangle
            //     Eigen::Matrix3d PolProj;
            //     PolProj.col(0) = m_Sys.GetDistance(t[0]) * m_Sys.GetMesh().InvJacobian(m_Sys.GetSource()) * g0;
            //     PolProj.col(1) = m_Sys.GetDistance(t[1]) * m_Sys.GetMesh().InvJacobian(m_Sys.GetSource()) * g1;
            //     PolProj.col(2) = m_Sys.GetDistance(t[2]) * m_Sys.GetMesh().InvJacobian(m_Sys.GetSource()) * g2;
            //     PolProj.row(2).setOnes();
            //     // Polar projection -> 3D
            //     Eigen::Matrix3d Cur3D;
            //     for (int j = 0; j < 3; ++j)
            //         Cur3D.col(j) = m_Sys.GetMesh().Vertex(t[j]);
            //     PolProj = (Cur3D * PolProj.inverse()).eval();
            //     Grad = (PolProj * Grad).eval();
            //     // 3D -> canonical 2D
            //     Grad = (m_Sys.GetMesh().InvJacobian(m_Parts[i].GetTriangle()) * Grad).eval();
            //     Grad = (m_Parts[i].LocalReferenceFrame().inverse() * Grad).eval();
            //     d -= m_Parts[i].MoveUntilEdge(-Grad.normalized(), d, m_Sys.GetMesh());
            // }
        }
    }
}