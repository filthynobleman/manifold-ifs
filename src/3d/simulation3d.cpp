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

    m_States.resize(2);
    for (auto& s : m_States)
        s.setLinSpaced(NumParticles, Seed, Seed + NumParticles - 1);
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

Eigen::MatrixXd ifs::Simulation3D::GetBaryCoords() const
{
    Eigen::MatrixXd Baryc(m_Parts.size(), 3);
    for (int i = 0; i < m_Parts.size(); ++i)
        Baryc.row(i) = m_Parts[i].Position();
    return Baryc;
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
            // Get target attractor for this iteration
            int PrevPrevAttr = m_States[0][i] % m_Sys.NumAttractors();
            int PrevAttr = m_States[1][i] % m_Sys.NumAttractors();
            unsigned int State = m_States[1][i];
            int Attr = PrevAttr;
            if (m_SimType == ifs::SimulationType::NO_DUPLICATE && k > 0)
            {
                while (PrevAttr == Attr)
                {
                    State = ifs::RandHash(State);
                    Attr = State % m_Sys.NumAttractors();
                }
            }
            else if (m_SimType == ifs::SimulationType::AVOID_OPPOSITE && k > 0)
            {
                do
                {
                    State = ifs::RandHash(State);
                    Attr = State % m_Sys.NumAttractors();
                }
                while ((Attr + m_Sys.NumAttractors() / 2) % m_Sys.NumAttractors() == PrevAttr);
            }
            else if (m_SimType == ifs::SimulationType::AVOID_NEIGHBOR && k > 1)
            {
                if (PrevAttr == PrevPrevAttr)
                {
                    bool IsNeighbor = (Attr + 1) % m_Sys.NumAttractors() == PrevAttr ||
                                      (PrevAttr + 1) % m_Sys.NumAttractors() == Attr;
                    do
                    {
                        State = ifs::RandHash(State);
                        Attr = State % m_Sys.NumAttractors();
                        IsNeighbor = (Attr + 1) % m_Sys.NumAttractors() == PrevAttr ||
                                     (PrevAttr + 1) % m_Sys.NumAttractors() == Attr;
                    } while (IsNeighbor);
                }
            }
            else
            {
                State = ifs::RandHash(State);
                Attr = State % m_Sys.NumAttractors();
            }
            m_States[0][i] = PrevAttr;
            m_States[1][i] = State;

            // Current distance from attractor
            double CurD = m_Sys.GetAttractor(Attr).GetDistance(m_Parts[i].GetTriangle(), m_Parts[i].Position());
            // Compute movement
            double Move = CurD * (1 - m_Sys.GetAttraction());
            // Move toward attractor
            m_Parts[i].Move(Move, m_Sys.GetAttractor(Attr));

            // if (i == 0)
        }
    }
}