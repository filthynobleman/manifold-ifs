/**
 * @file        simulation2d.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#include <ifs/2d/simulation2d.hpp>

#include <ifs/utils/utils.hpp>

ifs::Simulation2D::Simulation2D(const ifs::IFS2D &System, 
                                int NumParticles, 
                                ifs::SimulationType SimType,
                                int Seed)
    : m_Sys(System), m_SimType(SimType)
{
    m_Pos.setZero(NumParticles, 2);
    m_States.setLinSpaced(NumParticles, Seed, Seed + NumParticles - 1);
}

ifs::Simulation2D::Simulation2D(const ifs::Simulation2D &Sim)
    : m_Sys(Sim.m_Sys), m_SimType(Sim.m_SimType)
{
    m_Pos = Sim.m_Pos;
    m_States = Sim.m_States;
}

ifs::Simulation2D::Simulation2D(ifs::Simulation2D &&Sim)
    : m_Sys(Sim.m_Sys), m_SimType(Sim.m_SimType)
{
    m_Pos = std::move(Sim.m_Pos);
    m_States = std::move(Sim.m_States);
}

ifs::Simulation2D::~Simulation2D() { }

const Eigen::MatrixXd &ifs::Simulation2D::GetPositions() const { return m_Pos; }

void ifs::Simulation2D::ApplyStep()
{
    ApplySteps(1);
}

void ifs::Simulation2D::ApplySteps(int NumSteps)
{
    #pragma omp parallel for
    for (int i = 0; i < m_Pos.rows(); ++i)
    {
        for (int k = 0; k < NumSteps; ++k)
        {
            int PrevAttr = m_States[i]  % m_Sys.NumDisplacers();
            unsigned int State = m_States[i];
            int Attr = PrevAttr;
            if (m_SimType == ifs::SimulationType::NO_DUPLICATE && k > 0)
            {
                do
                {
                    State = ifs::RandHash(State);
                    Attr = State % m_Sys.NumDisplacers();
                } while (Attr == PrevAttr);
            }
            else if (m_SimType == ifs::SimulationType::AVOID_OPPOSITE && k > 0)
            {
                do
                {
                    State = ifs::RandHash(State);
                    Attr = State % m_Sys.NumDisplacers();
                } while ((Attr + m_Sys.NumDisplacers() / 2) % m_Sys.NumDisplacers() == PrevAttr);
            }
            else
            {
                State = ifs::RandHash(State);
                Attr = State % m_Sys.NumDisplacers();
            }
            m_States[i] = State;
            m_Pos.row(i) *= m_Sys.GetAttraction();
            m_Pos.row(i) += (1 - m_Sys.GetAttraction()) * m_Sys.GetDisplacer(Attr);
        }
    }
}

ifs::Image ifs::Simulation2D::AsImage(int Size) const
{
    // Compute the bounding box
    Eigen::Vector2d BBbr = m_Pos.colwise().minCoeff();
    Eigen::Vector2d BBtl = m_Pos.colwise().maxCoeff();
    double BBSize = (BBtl - BBbr).maxCoeff();

    // Make the bounding box slightly larger to ensure some gap on sides
    BBbr = BBbr.array() - 0.05 * BBSize;
    BBSize *= 1.1;

    // Initialize image
    ifs::Image Img(Size, Size, 1);

    // Fill pixels
    for (int i = 0; i < m_Pos.rows(); ++i)
    {
        // Get position in pixel space
        int x = std::round(Size * (m_Pos(i, 0) - BBbr.x()) / BBSize);
        x = std::min(Size - 1, std::max(0, x));
        int y = std::round(Size * (m_Pos(i, 1) - BBbr.y()) / BBSize);
        y = std::min(Size - 1, std::max(0, y));
        Img.SetPixel(x, y, std::numeric_limits<unsigned char>::max());
    }

    return Img;
}