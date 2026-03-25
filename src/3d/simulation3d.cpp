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
                                ifs::SimulationType SimType,
                                int Seed)
    : m_Sys(Sys), m_SimType(SimType)
{
    m_Parts.reserve(NumParticles);
    for (int i = 0; i < NumParticles; ++i)
        m_Parts.emplace_back(Sys.GetSource(), m_Sys.GetMesh());

    m_States.setLinSpaced(NumParticles, Seed, Seed + NumParticles - 1);
}

ifs::Simulation3D::Simulation3D(const ifs::Simulation3D &Sim)
    : m_Sys(Sim.m_Sys), m_SimType(Sim.m_SimType)
{
    m_Parts = Sim.m_Parts;
    m_States = Sim.m_States;
}

ifs::Simulation3D::Simulation3D(ifs::Simulation3D &&Sim)
    : m_Sys(Sim.m_Sys), m_SimType(Sim.m_SimType)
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

Eigen::VectorXi ifs::Simulation3D::GetTriangles() const
{
    Eigen::VectorXi Tris(m_Parts.size());
    #pragma omp parallel for
    for (int i = 0; i < m_Parts.size(); ++i)
        Tris[i] = m_Parts[i].GetTriangle();
    return Tris;
}

void ifs::Simulation3D::ApplyStep() { ApplySteps(1); }

#include <iostream>

void ifs::Simulation3D::ApplySteps(int NSteps)
{
    for (int k = 0; k < NSteps; ++k)
    {
        std::cout << k  << std::endl;
        #pragma omp parallel for
        for (int i = 0; i < m_Parts.size(); ++i)
        {
            // std::cout << "  " << i << std::endl;;
            // Get target attractor for this iteration
            int PrevAttr = m_States[i] % m_Sys.NumAttractors();
            int Attr = PrevAttr;
            if (m_SimType == ifs::SimulationType::REGULAR)
            {
                m_States[i] = ifs::RandHash(m_States[i]);
                Attr = m_States[i] % m_Sys.NumAttractors();
            }
            else
            {
                while (PrevAttr == Attr)
                {
                    m_States[i] = ifs::RandHash(m_States[i]);
                    Attr = m_States[i] % m_Sys.NumAttractors();
                }
            }

            // Current distance from attractor
            double CurD = m_Sys.GetAttractor(Attr).GetDistance(m_Parts[i].GetTriangle(), m_Parts[i].Position());
            // Compute movement
            double Move = CurD * (1 - m_Sys.GetAttraction());
            // Move toward attractor
            m_Parts[i].Move(Move, m_Sys.GetAttractor(Attr));
        }
    }
}