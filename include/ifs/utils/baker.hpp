/**
 * @file        baker.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-03-25
 */
#pragma once


#include <ifs/utils/utils.hpp>
#include <ifs/utils/image.hpp>
#include <ifs/3d/mesh.hpp>
#include <ifs/3d/simulation3d.hpp>



namespace ifs
{
    
ifs::Image BakeSimulationTexture(const ifs::Mesh& M,
                                 const ifs::Simulation3D& Sim,
                                 double Decay,
                                 size_t TexSize);

} // namespace ifs
