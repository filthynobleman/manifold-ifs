/**
 * @file        image.cpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#include <ifs/utils/image.hpp>


// Private (static) stb implementation: avoids clashes with other copies of stb
// linked into the same executable (e.g. the one bundled with Polyscope).
#define STB_IMAGE_STATIC
#define STB_IMAGE_IMPLEMENTATION
#include <stb_image.h>
#define STB_IMAGE_WRITE_STATIC
#define STB_IMAGE_WRITE_IMPLEMENTATION
#include <stb_image_write.h>


#include <cstdlib>
#include <cstring>
#include <limits>
#include <sstream>
#include <stdexcept>


ifs::Image::Image(const std::string &Filename)
{
    stbi_set_flip_vertically_on_load(true);

    m_Data = stbi_load(Filename.c_str(), &m_Width, &m_Height, &m_NCh, 0);
    if (m_Data == nullptr)
    {
        std::stringstream ss;
        ss << "Cannot read image file " << Filename << ".";
        throw std::runtime_error(ss.str());
    }
}

ifs::Image::Image(int Width, int Height, int NCh)
    : m_Width(Width), m_Height(Height), m_NCh(NCh)
{
    size_t BufSize = (size_t)m_Width * (size_t)m_Height * (size_t)m_NCh;
    m_Data = (unsigned char*)calloc(BufSize, sizeof(unsigned char));
    if (m_Data == nullptr)
    {
        std::stringstream ss;
        ss << "Cannot allocate image with size " << Width << "x" << Height << "x" << NCh << '.';
        throw std::runtime_error(ss.str());
    }
    // If alpha, set all visible
    if (m_NCh == 4)
    {
        for (size_t p = 0; p < (size_t)m_Width * (size_t)m_Height; ++p)
            m_Data[4 * p + 3] = std::numeric_limits<unsigned char>::max();
    }
}

ifs::Image::Image(const ifs::Image &Img)
    : m_Width(Img.m_Width), m_Height(Img.m_Height), m_NCh(Img.m_NCh)
{
    size_t BufSize = (size_t)m_Width * (size_t)m_Height * (size_t)m_NCh;
    m_Data = (unsigned char*)malloc(BufSize * sizeof(unsigned char));
    if (m_Data == nullptr)
    {
        std::stringstream ss;
        ss << "Cannot allocate image with size " << m_Width << "x" << m_Height << "x" << m_NCh << '.';
        throw std::runtime_error(ss.str());
    }
    m_Data = (unsigned char*)std::memcpy(m_Data, Img.m_Data, BufSize * sizeof(unsigned char));
    if (m_Data == nullptr)
    {
        std::stringstream ss;
        ss << "Cannot copy image with size " << m_Width << "x" << m_Height << "x" << m_NCh << '.';
        throw std::runtime_error(ss.str());
    }
}

ifs::Image::Image(ifs::Image &&Img)
    : m_Width(Img.m_Width), m_Height(Img.m_Height), m_NCh(Img.m_NCh)
{
    m_Data = Img.m_Data;
    Img.m_Data = nullptr;
}

ifs::Image& ifs::Image::operator=(const ifs::Image &Img)
{
    if (this == &Img)
        return *this;
    std::free(m_Data);
    m_Data = nullptr;
    m_Width = Img.m_Width;
    m_Height = Img.m_Height;
    m_NCh = Img.m_NCh;
    size_t BufSize = (size_t)m_Width * (size_t)m_Height * (size_t)m_NCh;
    m_Data = (unsigned char*)malloc(BufSize * sizeof(unsigned char));
    if (m_Data == nullptr)
    {
        std::stringstream ss;
        ss << "Cannot allocate image with size " << m_Width << "x" << m_Height << "x" << m_NCh << '.';
        throw std::runtime_error(ss.str());
    }
    m_Data = (unsigned char*)std::memcpy(m_Data, Img.m_Data, BufSize * sizeof(unsigned char));
    if (m_Data == nullptr)
    {
        std::stringstream ss;
        ss << "Cannot copy image with size " << m_Width << "x" << m_Height << "x" << m_NCh << '.';
        throw std::runtime_error(ss.str());
    }

    return *this;
}

ifs::Image& ifs::Image::operator=(ifs::Image &&Img)
{
    if (this == &Img)
        return *this;
    std::free(m_Data);
    m_Width = Img.m_Width;
    m_Height = Img.m_Height;
    m_NCh = Img.m_NCh;
    m_Data = Img.m_Data;
    Img.m_Data = nullptr;

    return *this;
}

ifs::Image::~Image()
{
    // Buffers come from malloc/calloc (directly or through stb_image)
    std::free(m_Data);
}

int ifs::Image::GetWidth() const { return m_Width; }
int ifs::Image::GetHeight() const { return m_Height; }
int ifs::Image::GetNumChannels() const { return m_NCh; }

void ifs::Image::GetPixel(int i, int j, 
                          unsigned char &p) const
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    if (m_NCh != 1)
    {
        std::stringstream ss;
        ss << "Image has " << m_NCh << " channels. Cannot treat pixels as values." ;
        throw std::runtime_error(ss.str());
    }
    p = m_Data[PixIdx];
}

void ifs::Image::GetPixel(int i, int j, 
                          unsigned char &p, unsigned char &a) const
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    if (m_NCh != 2)
    {
        std::stringstream ss;
        ss << "Image has " << m_NCh << " channels. Cannot treat pixels as values+alpha." ;
        throw std::runtime_error(ss.str());
    }
    p = m_Data[PixIdx];
    a = m_Data[PixIdx + 1];
}

void ifs::Image::GetPixel(int i, int j, 
                          unsigned char &r, unsigned char &g, unsigned char &b) const
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    if (m_NCh != 3)
    {
        std::stringstream ss;
        ss << "Image has " << m_NCh << " channels. Cannot treat pixels as RGBs." ;
        throw std::runtime_error(ss.str());
    }
    r = m_Data[PixIdx];
    g = m_Data[PixIdx + 1];
    b = m_Data[PixIdx + 2];
}

void ifs::Image::GetPixel(int i, int j, 
                          unsigned char &r, unsigned char &g, unsigned char &b, unsigned char &a) const
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    if (m_NCh != 4)
    {
        std::stringstream ss;
        ss << "Image has " << m_NCh << " channels. Cannot treat pixels as RGBAs." ;
        throw std::runtime_error(ss.str());
    }
    r = m_Data[PixIdx];
    g = m_Data[PixIdx + 1];
    b = m_Data[PixIdx + 2];
    a = m_Data[PixIdx + 3];
}

void ifs::Image::SetPixel(int i, int j, 
                          unsigned char p)
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    for (int k = 0; k < std::min(m_NCh, 3); ++k)
        m_Data[PixIdx + k] = p;
    if (m_NCh == 4)
        m_Data[PixIdx + 3] = std::numeric_limits<unsigned char>::max();
}

void ifs::Image::SetPixel(int i, int j, 
                          unsigned char p, unsigned char a)
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    if (m_NCh == 2)
    {
        m_Data[PixIdx] = p;
        m_Data[PixIdx + 1] = a;
    }
    else if (m_NCh == 4)
    {
        for (int k = 0; k < 3; ++k)
            m_Data[PixIdx + k] = p;
        m_Data[PixIdx + 3] = a;
    }
    else
    {
        std::stringstream ss;
        ss << "Image has " << m_NCh << " channels. Cannot set pixels as value+alpha.";
        throw std::runtime_error(ss.str());
    }
}

void ifs::Image::SetPixel(int i, int j, 
                          unsigned char r, unsigned char g, unsigned char b)
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    if (m_NCh < 3)
    {
        std::stringstream ss;
        ss << "Image has " << m_NCh << " channels. Cannot set pixels as RGB.";
        throw std::runtime_error(ss.str());
    }
    m_Data[PixIdx] = r;
    m_Data[PixIdx + 1] = g;
    m_Data[PixIdx + 2] = b;
    if (m_NCh == 4)
        m_Data[PixIdx + 3] = std::numeric_limits<unsigned char>::max();
}

void ifs::Image::SetPixel(int i, int j, 
                          unsigned char r, unsigned char g, unsigned char b, unsigned char a)
{
    size_t PixIdx = m_NCh * (m_Width * j + i);
    if (m_NCh < 4)
    {
        std::stringstream ss;
        ss << "Image has " << m_NCh << " channels. Cannot set pixels as RGBA.";
        throw std::runtime_error(ss.str());
    }
    m_Data[PixIdx] = r;
    m_Data[PixIdx + 1] = g;
    m_Data[PixIdx + 2] = b;
    m_Data[PixIdx + 3] = a;
}

bool ifs::Image::Export(const std::string &Filename) const
{
    stbi_flip_vertically_on_write(true);
    int Succ = stbi_write_png(Filename.c_str(), m_Width, m_Height, m_NCh, m_Data, m_Width * m_NCh);
    return Succ != 0;
}