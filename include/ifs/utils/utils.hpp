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

// Windows headers define min/max macros that clash with std::min/std::max
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif
#include <cmath>

#include <Eigen/Dense>

#include <ifs/utils/image.hpp>
#include <ifs/utils/io.hpp>


namespace ifs
{

// Portable replacement for M_PI, which is not part of the C++ standard
// and is not defined by every toolchain (e.g., MSVC without _USE_MATH_DEFINES
// placed before the very first inclusion of <cmath>).
constexpr double PI = 3.14159265358979323846;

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

enum SimulationType
{
    // At every iteration, a random attractor is chosen
    REGULAR,

    // At every iteration, a random attractor different from the previous one is chosen
    NO_DUPLICATE,

    // At every iteration, if the same attractor has been chosen twice in a row,
    // its neighbors are not selectable
    AVOID_NEIGHBOR,

    // At every iteration, avoid chosing the attractor in the oppposite
    // direction from the last chosen attractor (only for even number of attractors)
    AVOID_OPPOSITE
};

}
