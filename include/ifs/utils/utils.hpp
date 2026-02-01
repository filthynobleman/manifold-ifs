/**
 * @file        utils.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#pragma once

#define NOMINMAX
#define _USE_MATH_DEFINES
#include <math.h>

#include <Eigen/Dense>

#include <ifs/utils/image.hpp>
#include <ifs/utils/io.hpp>

namespace Eigen
{
    
inline Eigen::internal::all_t all = Eigen::placeholders::all;

} // namespace Eigen


namespace ifs
{

inline unsigned int RandHash(unsigned int State)
{
    State ^= 2747636419u;
    State *= 2654435769u;
    State ^= State >> 16;
    State *= 2654435769u;
    State ^= State >> 16;
    State *= 2654435769u;
    return State;
}

}