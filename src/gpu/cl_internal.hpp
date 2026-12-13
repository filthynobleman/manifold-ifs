/**
 * @file        cl_internal.hpp
 *
 * @brief       Internal OpenCL helpers: shared context, RAII handles, error checks.
 *              Only included by the sources compiled with OpenCL support.
 *
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 *
 * @date        2026-12-13
 */
#pragma once

#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 120
#endif
#include <CL/cl.h>

#include <cstddef>
#include <string>
#include <utility>
#include <vector>


namespace ifs
{
namespace gpu
{
namespace detail
{

// Throws std::runtime_error describing the failed call
void Check(cl_int Err, const char* What);

// Shared OpenCL state (one device, one in-order queue, the compiled program)
struct Context
{
    cl_platform_id Platform = nullptr;
    cl_device_id Device = nullptr;
    cl_context Ctx = nullptr;
    cl_command_queue Queue = nullptr;
    cl_program Program = nullptr;
    bool IsGPU = false;
    std::string Description;
};

// The selected context, or nullptr if none is usable (initialized once, thread safe)
Context* GetContext();

// Owning handle of a device buffer
class Buffer
{
    cl_mem m_Mem = nullptr;
    size_t m_Bytes = 0;
public:
    Buffer() = default;
    Buffer(Context& C, size_t Bytes, const void* Host = nullptr, cl_mem_flags Flags = CL_MEM_READ_WRITE);
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    Buffer(Buffer&& B) noexcept : m_Mem(B.m_Mem), m_Bytes(B.m_Bytes) { B.m_Mem = nullptr; B.m_Bytes = 0; }
    Buffer& operator=(Buffer&& B) noexcept
    {
        std::swap(m_Mem, B.m_Mem);
        std::swap(m_Bytes, B.m_Bytes);
        return *this;
    }
    ~Buffer();

    cl_mem Get() const { return m_Mem; }
    const cl_mem* Ptr() const { return &m_Mem; }
    size_t Bytes() const { return m_Bytes; }
    void Write(Context& C, const void* Host, size_t Bytes, size_t Offset = 0);
    void Read(Context& C, void* Host, size_t Bytes, size_t Offset = 0) const;
    void Fill(Context& C, unsigned char Value);
};

// Owning handle of a kernel (kernels hold their arguments: one per user)
class Kernel
{
    cl_kernel m_Kernel = nullptr;
    std::string m_Name;
public:
    Kernel() = default;
    Kernel(Context& C, const char* Name);
    Kernel(const Kernel&) = delete;
    Kernel& operator=(const Kernel&) = delete;
    Kernel(Kernel&& K) noexcept : m_Kernel(K.m_Kernel), m_Name(std::move(K.m_Name)) { K.m_Kernel = nullptr; }
    Kernel& operator=(Kernel&& K) noexcept
    {
        std::swap(m_Kernel, K.m_Kernel);
        std::swap(m_Name, K.m_Name);
        return *this;
    }
    ~Kernel();

    cl_kernel Get() const { return m_Kernel; }

    // Sets argument Index
    template <typename T>
    void Arg(cl_uint Index, const T& Value)
    {
        Check(clSetKernelArg(m_Kernel, Index, sizeof(T), &Value), m_Name.c_str());
    }
    void Arg(cl_uint Index, const Buffer& B)
    {
        Check(clSetKernelArg(m_Kernel, Index, sizeof(cl_mem), B.Ptr()), m_Name.c_str());
    }

    // Sets all the arguments, in order
    template <typename... A>
    Kernel& Args(const A&... Values)
    {
        cl_uint i = 0;
        (Arg(i++, Values), ...);
        return *this;
    }

    // Runs over N work items (asynchronously, on the in-order queue)
    void Run(Context& C, size_t N);
};

} // namespace detail
} // namespace gpu
} // namespace ifs
