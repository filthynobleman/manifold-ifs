/**
 * @file        opencl.hpp
 *
 * @brief       Selection of the compute backend (CPU or OpenCL device).
 *
 * @details     The OpenCL device is chosen once, on first use:
 *              - the environment variable IFS_OPENCL_DEVICE selects a device by index
 *                (as listed by ListDevices) or by a case-insensitive part of its name;
 *              - otherwise, the first GPU supporting double precision is used.
 *              Kernels run in double precision, so devices without cl_khr_fp64 are
 *              never selected.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma once

#include <string>
#include <vector>


namespace ifs
{

enum class Backend
{
    CPU,        // OpenMP on the host
    OPENCL,     // OpenCL device (any type); an error if none is usable
    AUTO        // OpenCL GPU if one is usable, CPU otherwise
};

// Parses "cpu", "opencl"/"gpu", "auto" (case insensitive); throws std::invalid_argument
ifs::Backend ParseBackend(const std::string& Name);
std::string ToString(ifs::Backend B);

namespace gpu
{

// Whether the library was built with OpenCL support
bool Compiled();

// Human readable list of the OpenCL devices ("index: platform / device [type, fp64]")
std::vector<std::string> ListDevices();

// Description of the selected device, or why none could be selected
std::string DeviceDescription();

/**
 * Resolves the requested backend to the one that will actually run (CPU or OPENCL).
 * OPENCL throws std::runtime_error if no usable device exists; AUTO falls back to the
 * CPU when no GPU is usable (CPU OpenCL devices are only used when asked explicitly).
 */
ifs::Backend Resolve(ifs::Backend Requested);

} // namespace gpu
} // namespace ifs
