/**
 * @file        opencl.cpp
 *
 * @brief       Backend selection and shared OpenCL context.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#include <ifs/gpu/opencl.hpp>

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef IFS_HAS_OPENCL
#include "cl_internal.hpp"
#include "ifs_kernels_src.h"     // generated: IFS_KERNELS_SRC
#include <memory>
#include <mutex>
#endif


namespace
{

std::string Lower(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(), [] (unsigned char c) { return (char)std::tolower(c); });
    return s;
}

} // anonymous namespace


ifs::Backend ifs::ParseBackend(const std::string& Name)
{
    const std::string s = Lower(Name);
    if (s == "cpu")
        return ifs::Backend::CPU;
    if (s == "opencl" || s == "gpu")
        return ifs::Backend::OPENCL;
    if (s == "auto")
        return ifs::Backend::AUTO;
    throw std::invalid_argument("Invalid backend '" + Name + "' (expected cpu, opencl or auto).");
}

std::string ifs::ToString(ifs::Backend B)
{
    switch (B)
    {
    case ifs::Backend::CPU:    return "cpu";
    case ifs::Backend::OPENCL: return "opencl";
    case ifs::Backend::AUTO:   return "auto";
    }
    return "auto";
}


#ifndef IFS_HAS_OPENCL

bool ifs::gpu::Compiled() { return false; }
std::vector<std::string> ifs::gpu::ListDevices() { return {}; }
std::string ifs::gpu::DeviceDescription() { return "built without OpenCL support"; }

ifs::Backend ifs::gpu::Resolve(ifs::Backend Requested)
{
    if (Requested == ifs::Backend::OPENCL)
        throw std::runtime_error("OpenCL backend requested, but the library was built without OpenCL support.");
    return ifs::Backend::CPU;
}

#else

namespace
{

using ifs::gpu::detail::Context;

const char* ErrorName(cl_int e)
{
    switch (e)
    {
    case CL_DEVICE_NOT_FOUND:               return "CL_DEVICE_NOT_FOUND";
    case CL_DEVICE_NOT_AVAILABLE:           return "CL_DEVICE_NOT_AVAILABLE";
    case CL_COMPILER_NOT_AVAILABLE:         return "CL_COMPILER_NOT_AVAILABLE";
    case CL_MEM_OBJECT_ALLOCATION_FAILURE:  return "CL_MEM_OBJECT_ALLOCATION_FAILURE";
    case CL_OUT_OF_RESOURCES:               return "CL_OUT_OF_RESOURCES";
    case CL_OUT_OF_HOST_MEMORY:             return "CL_OUT_OF_HOST_MEMORY";
    case CL_BUILD_PROGRAM_FAILURE:          return "CL_BUILD_PROGRAM_FAILURE";
    case CL_INVALID_VALUE:                  return "CL_INVALID_VALUE";
    case CL_INVALID_PLATFORM:               return "CL_INVALID_PLATFORM";
    case CL_INVALID_DEVICE:                 return "CL_INVALID_DEVICE";
    case CL_INVALID_CONTEXT:                return "CL_INVALID_CONTEXT";
    case CL_INVALID_COMMAND_QUEUE:          return "CL_INVALID_COMMAND_QUEUE";
    case CL_INVALID_MEM_OBJECT:             return "CL_INVALID_MEM_OBJECT";
    case CL_INVALID_BUFFER_SIZE:            return "CL_INVALID_BUFFER_SIZE";
    case CL_INVALID_PROGRAM_EXECUTABLE:     return "CL_INVALID_PROGRAM_EXECUTABLE";
    case CL_INVALID_KERNEL_NAME:            return "CL_INVALID_KERNEL_NAME";
    case CL_INVALID_KERNEL_ARGS:            return "CL_INVALID_KERNEL_ARGS";
    case CL_INVALID_ARG_INDEX:              return "CL_INVALID_ARG_INDEX";
    case CL_INVALID_ARG_VALUE:              return "CL_INVALID_ARG_VALUE";
    case CL_INVALID_ARG_SIZE:               return "CL_INVALID_ARG_SIZE";
    case CL_INVALID_WORK_GROUP_SIZE:        return "CL_INVALID_WORK_GROUP_SIZE";
    case CL_INVALID_WORK_ITEM_SIZE:         return "CL_INVALID_WORK_ITEM_SIZE";
    case CL_INVALID_GLOBAL_WORK_SIZE:       return "CL_INVALID_GLOBAL_WORK_SIZE";
    case -1001:                             return "CL_PLATFORM_NOT_FOUND_KHR (no OpenCL runtime installed)";
    default:                                return "OpenCL error";
    }
}

struct DeviceInfo
{
    cl_platform_id Platform;
    cl_device_id Device;
    std::string Name;
    cl_device_type Type;
    bool FP64;
    bool Unified;
};

std::string GetString(cl_device_id d, cl_device_info What)
{
    size_t n = 0;
    if (clGetDeviceInfo(d, What, 0, nullptr, &n) != CL_SUCCESS || n == 0)
        return "";
    std::string s(n, '\0');
    clGetDeviceInfo(d, What, n, &s[0], nullptr);
    while (!s.empty() && (s.back() == '\0' || s.back() == ' '))
        s.pop_back();
    return s;
}

std::string GetString(cl_platform_id p, cl_platform_info What)
{
    size_t n = 0;
    if (clGetPlatformInfo(p, What, 0, nullptr, &n) != CL_SUCCESS || n == 0)
        return "";
    std::string s(n, '\0');
    clGetPlatformInfo(p, What, n, &s[0], nullptr);
    while (!s.empty() && (s.back() == '\0' || s.back() == ' '))
        s.pop_back();
    return s;
}

std::vector<DeviceInfo> Enumerate()
{
    std::vector<DeviceInfo> Res;
    cl_uint NP = 0;
    if (clGetPlatformIDs(0, nullptr, &NP) != CL_SUCCESS || NP == 0)
        return Res;
    std::vector<cl_platform_id> Platforms(NP);
    clGetPlatformIDs(NP, Platforms.data(), nullptr);
    for (cl_platform_id p : Platforms)
    {
        cl_uint ND = 0;
        if (clGetDeviceIDs(p, CL_DEVICE_TYPE_ALL, 0, nullptr, &ND) != CL_SUCCESS || ND == 0)
            continue;
        std::vector<cl_device_id> Devices(ND);
        clGetDeviceIDs(p, CL_DEVICE_TYPE_ALL, ND, Devices.data(), nullptr);
        const std::string PName = GetString(p, CL_PLATFORM_NAME);
        for (cl_device_id d : Devices)
        {
            DeviceInfo I;
            I.Platform = p;
            I.Device = d;
            I.Name = PName + " / " + GetString(d, CL_DEVICE_NAME);
            clGetDeviceInfo(d, CL_DEVICE_TYPE, sizeof(I.Type), &I.Type, nullptr);
            cl_device_fp_config FP = 0;
            clGetDeviceInfo(d, CL_DEVICE_DOUBLE_FP_CONFIG, sizeof(FP), &FP, nullptr);
            I.FP64 = FP != 0;
            cl_bool U = CL_FALSE;
            clGetDeviceInfo(d, CL_DEVICE_HOST_UNIFIED_MEMORY, sizeof(U), &U, nullptr);
            I.Unified = U == CL_TRUE;
            Res.push_back(I);
        }
    }
    return Res;
}

std::string Describe(const DeviceInfo& I)
{
    std::string Type = (I.Type & CL_DEVICE_TYPE_GPU) ? "GPU" : (I.Type & CL_DEVICE_TYPE_CPU) ? "CPU" : "accelerator";
    return I.Name + " [" + Type + (I.FP64 ? ", fp64" : ", no fp64") + "]";
}

// Picks the device: IFS_OPENCL_DEVICE, else a GPU with fp64 (discrete first), else any fp64 device
int Pick(const std::vector<DeviceInfo>& Devs, std::string& Why)
{
    if (const char* Env = std::getenv("IFS_OPENCL_DEVICE"))
    {
        const std::string Want = Lower(Env);
        char* End = nullptr;
        long Idx = std::strtol(Env, &End, 10);
        int Found = -1;
        if (End != Env && *End == '\0')
            Found = (Idx >= 0 && Idx < (long)Devs.size()) ? (int)Idx : -1;
        else
            for (size_t i = 0; i < Devs.size() && Found < 0; ++i)
                if (Lower(Devs[i].Name).find(Want) != std::string::npos)
                    Found = (int)i;
        if (Found < 0)
        {
            Why = std::string("IFS_OPENCL_DEVICE=") + Env + " matches no OpenCL device";
            return -1;
        }
        if (!Devs[Found].FP64)
        {
            Why = Describe(Devs[Found]) + " does not support double precision";
            return -1;
        }
        return Found;
    }
    int Best = -1;
    int BestScore = -1;
    for (size_t i = 0; i < Devs.size(); ++i)
    {
        if (!Devs[i].FP64)
            continue;
        int Score = 1;
        if (Devs[i].Type & CL_DEVICE_TYPE_GPU)
            Score = Devs[i].Unified ? 2 : 3;
        if (Score > BestScore)
        {
            Best = (int)i;
            BestScore = Score;
        }
    }
    if (Best < 0)
        Why = Devs.empty() ? "no OpenCL device found" : "no OpenCL device supports double precision";
    return Best;
}

Context* g_Context = nullptr;
std::string g_Why;
std::once_flag g_Once;

void Init()
{
    try
    {
        std::vector<DeviceInfo> Devs = Enumerate();
        int i = Pick(Devs, g_Why);
        if (i < 0)
            return;
        auto C = std::make_unique<Context>();
        C->Platform = Devs[i].Platform;
        C->Device = Devs[i].Device;
        C->IsGPU = (Devs[i].Type & CL_DEVICE_TYPE_GPU) != 0;
        C->Description = Describe(Devs[i]);
        cl_int Err = CL_SUCCESS;
        cl_context_properties Props[] = { CL_CONTEXT_PLATFORM, (cl_context_properties)C->Platform, 0 };
        C->Ctx = clCreateContext(Props, 1, &C->Device, nullptr, nullptr, &Err);
        ifs::gpu::detail::Check(Err, "clCreateContext");
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
        C->Queue = clCreateCommandQueue(C->Ctx, C->Device, 0, &Err);
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
        ifs::gpu::detail::Check(Err, "clCreateCommandQueue");
        const char* Src = reinterpret_cast<const char*>(IFS_KERNELS_SRC);
        C->Program = clCreateProgramWithSource(C->Ctx, 1, &Src, nullptr, &Err);
        ifs::gpu::detail::Check(Err, "clCreateProgramWithSource");
        Err = clBuildProgram(C->Program, 1, &C->Device, "-cl-std=CL1.2", nullptr, nullptr);
        if (Err != CL_SUCCESS)
        {
            size_t n = 0;
            clGetProgramBuildInfo(C->Program, C->Device, CL_PROGRAM_BUILD_LOG, 0, nullptr, &n);
            std::string Log(n, '\0');
            if (n > 0)
                clGetProgramBuildInfo(C->Program, C->Device, CL_PROGRAM_BUILD_LOG, n, &Log[0], nullptr);
            g_Why = "cannot compile the kernels for " + C->Description + ":\n" + Log;
            return;
        }
        g_Context = C.release();
    }
    catch (const std::exception& e)
    {
        g_Why = e.what();
    }
}

} // anonymous namespace


void ifs::gpu::detail::Check(cl_int Err, const char* What)
{
    if (Err != CL_SUCCESS)
        throw std::runtime_error(std::string("OpenCL: ") + What + " failed with " + ErrorName(Err) +
                                 " (" + std::to_string(Err) + ").");
}

ifs::gpu::detail::Context* ifs::gpu::detail::GetContext()
{
    std::call_once(g_Once, Init);
    return g_Context;
}


ifs::gpu::detail::Buffer::Buffer(Context& C, size_t Bytes, const void* Host, cl_mem_flags Flags)
    : m_Bytes(Bytes)
{
    cl_int Err = CL_SUCCESS;
    // Zero-sized buffers are invalid: allocate at least one element
    const size_t n = std::max<size_t>(Bytes, 16);
    if (Host != nullptr && Bytes > 0)
    {
        m_Mem = clCreateBuffer(C.Ctx, Flags, n, nullptr, &Err);
        Check(Err, "clCreateBuffer");
        Write(C, Host, Bytes);
    }
    else
    {
        m_Mem = clCreateBuffer(C.Ctx, Flags, n, nullptr, &Err);
        Check(Err, "clCreateBuffer");
    }
}

ifs::gpu::detail::Buffer::~Buffer()
{
    if (m_Mem != nullptr)
        clReleaseMemObject(m_Mem);
}

void ifs::gpu::detail::Buffer::Write(Context& C, const void* Host, size_t Bytes, size_t Offset)
{
    if (Bytes == 0)
        return;
    Check(clEnqueueWriteBuffer(C.Queue, m_Mem, CL_TRUE, Offset, Bytes, Host, 0, nullptr, nullptr),
          "clEnqueueWriteBuffer");
}

void ifs::gpu::detail::Buffer::Read(Context& C, void* Host, size_t Bytes, size_t Offset) const
{
    if (Bytes == 0)
        return;
    Check(clEnqueueReadBuffer(C.Queue, m_Mem, CL_TRUE, Offset, Bytes, Host, 0, nullptr, nullptr),
          "clEnqueueReadBuffer");
}

void ifs::gpu::detail::Buffer::Fill(Context& C, unsigned char Value)
{
    if (m_Bytes == 0)
        return;
    Check(clEnqueueFillBuffer(C.Queue, m_Mem, &Value, 1, 0, m_Bytes, 0, nullptr, nullptr), "clEnqueueFillBuffer");
}


ifs::gpu::detail::Kernel::Kernel(Context& C, const char* Name)
    : m_Name(Name)
{
    cl_int Err = CL_SUCCESS;
    m_Kernel = clCreateKernel(C.Program, Name, &Err);
    Check(Err, Name);
}

ifs::gpu::detail::Kernel::~Kernel()
{
    if (m_Kernel != nullptr)
        clReleaseKernel(m_Kernel);
}

void ifs::gpu::detail::Kernel::Run(Context& C, size_t N)
{
    if (N == 0)
        return;
    // Let the runtime pick the work-group size; round the global size up to a multiple of 64
    const size_t Global = (N + 63) / 64 * 64;
    Check(clEnqueueNDRangeKernel(C.Queue, m_Kernel, 1, nullptr, &Global, nullptr, 0, nullptr, nullptr),
          m_Name.c_str());
}


bool ifs::gpu::Compiled() { return true; }

std::vector<std::string> ifs::gpu::ListDevices()
{
    std::vector<std::string> Res;
    std::vector<DeviceInfo> Devs = Enumerate();
    for (size_t i = 0; i < Devs.size(); ++i)
        Res.push_back(std::to_string(i) + ": " + Describe(Devs[i]));
    return Res;
}

std::string ifs::gpu::DeviceDescription()
{
    Context* C = detail::GetContext();
    return C ? C->Description : g_Why;
}

ifs::Backend ifs::gpu::Resolve(ifs::Backend Requested)
{
    if (Requested == ifs::Backend::CPU)
        return ifs::Backend::CPU;
    Context* C = detail::GetContext();
    if (Requested == ifs::Backend::OPENCL)
    {
        if (C == nullptr)
            throw std::runtime_error("OpenCL backend requested, but no device is usable: " + g_Why + '.');
        return ifs::Backend::OPENCL;
    }
    // AUTO: GPUs only (the OpenMP code is as fast as CPU OpenCL runtimes), unless a
    // device was chosen explicitly
    const bool Chosen = std::getenv("IFS_OPENCL_DEVICE") != nullptr;
    return (C != nullptr && (C->IsGPU || Chosen)) ? ifs::Backend::OPENCL : ifs::Backend::CPU;
}

#endif
