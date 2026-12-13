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
    : m_Sys(Sys), m_SimType(SimType), m_Step(0)
{
    m_Stats.fill(0);
    m_Parts.reserve(NumParticles);
    for (int i = 0; i < NumParticles; ++i)
        m_Parts.emplace_back(Sys.GetSource(), m_Sys.GetMesh());

    m_States.resize(2);
    for (auto& s : m_States)
        s.setLinSpaced(NumParticles, Seed, Seed + NumParticles - 1);
}

Eigen::MatrixXd ifs::Simulation3D::GetPositions() const
{
    Eigen::MatrixXd Pos;
    Pos.resize(m_Parts.size(), 3);
    #pragma omp parallel for
    for (int i = 0; i < (int)m_Parts.size(); ++i)
        Pos.row(i) = m_Parts[i].Position3D(m_Sys.GetMesh());
    return Pos;
}

Eigen::MatrixXd ifs::Simulation3D::GetBaryCoords() const
{
    Eigen::MatrixXd Baryc(m_Parts.size(), 3);
    #pragma omp parallel for
    for (int i = 0; i < (int)m_Parts.size(); ++i)
        Baryc.row(i) = m_Parts[i].Position();
    return Baryc;
}

Eigen::VectorXi ifs::Simulation3D::GetTriangles() const
{
    Eigen::VectorXi Tris(m_Parts.size());
    #pragma omp parallel for
    for (int i = 0; i < (int)m_Parts.size(); ++i)
        Tris[i] = m_Parts[i].GetTriangle();
    return Tris;
}

long long ifs::Simulation3D::NumIrregularMoves() const
{
    long long n = 0;
    for (size_t i = 1; i < m_Stats.size(); ++i)
        n += m_Stats[i];
    return n;
}

void ifs::Simulation3D::ApplyStep() { ApplySteps(1); }

void ifs::Simulation3D::ApplySteps(int NSteps)
{
    const int NAttr = m_Sys.NumAttractors();
    const int NParts = (int)m_Parts.size();
    const double Contraction = 1.0 - m_Sys.GetAttraction();

    for (int kk = 0; kk < NSteps; ++kk, ++m_Step)
    {
        const long long k = m_Step;
        long long Counts[5] = { 0, 0, 0, 0, 0 };

        // Particles cross a varying number of triangles: balance dynamically
        #pragma omp parallel
        {
            long long Local[5] = { 0, 0, 0, 0, 0 };
            #pragma omp for schedule(dynamic, 256)
            for (int i = 0; i < NParts; ++i)
            {
                // Get target attractor for this iteration
                int PrevPrevAttr = m_States[0][i] % NAttr;
                int PrevAttr = m_States[1][i] % NAttr;
                unsigned int State = m_States[1][i];
                int Attr = PrevAttr;
                if (m_SimType == ifs::SimulationType::NO_DUPLICATE && k > 0 && NAttr > 1)
                {
                    while (PrevAttr == Attr)
                    {
                        State = ifs::RandHash(State);
                        Attr = State % NAttr;
                    }
                }
                else if (m_SimType == ifs::SimulationType::AVOID_OPPOSITE && k > 0 && NAttr > 1)
                {
                    do
                    {
                        State = ifs::RandHash(State);
                        Attr = State % NAttr;
                    }
                    while ((Attr + NAttr / 2) % NAttr == PrevAttr);
                }
                else if (m_SimType == ifs::SimulationType::AVOID_NEIGHBOR && k > 1 && NAttr > 1)
                {
                    // NOTE: as in the original implementation, when the last two
                    // attractors differ the previous one is repeated.
                    if (PrevAttr == PrevPrevAttr)
                    {
                        bool IsNeighbor;
                        do
                        {
                            State = ifs::RandHash(State);
                            Attr = State % NAttr;
                            IsNeighbor = (Attr + 1) % NAttr == PrevAttr ||
                                         (PrevAttr + 1) % NAttr == Attr;
                        } while (IsNeighbor);
                    }
                }
                else
                {
                    State = ifs::RandHash(State);
                    Attr = State % NAttr;
                }
                m_States[0][i] = PrevAttr;
                m_States[1][i] = State;

                const ifs::ExpMapUV& Map = m_Sys.GetAttractor(Attr);
                // Current distance from attractor
                double CurD = Map.GetDistance(m_Parts[i].GetTriangle(), m_Parts[i].Position());
                // Move toward attractor
                ifs::MoveStatus Status = m_Parts[i].Move(CurD * Contraction, Map);
                Local[(int)Status]++;
            }
            #pragma omp critical
            {
                for (int s = 0; s < 5; ++s)
                    Counts[s] += Local[s];
            }
        }

        for (int s = 0; s < 5; ++s)
            m_Stats[s] += Counts[s];
    }
}
