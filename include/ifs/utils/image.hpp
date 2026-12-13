/**
 * @file        image.hpp
 * 
 * @brief       
 * 
 * @author      Filippo Maggioli (maggioli.filippo@gmail.com)
 * 
 * @date        2026-02-01
 */
#pragma once

#include <string>
#include <stdexcept>

namespace ifs
{

class Image
{
private:
    unsigned char* m_Data;
    int m_Width;
    int m_Height;
    int m_NCh;

public:
    Image(const std::string& Filename);
    Image(int Width, int Height, int NCh = 3);
    Image(const ifs::Image& Img);
    Image(ifs::Image&& Img);
    ifs::Image& operator=(const ifs::Image& Img);
    ifs::Image& operator=(ifs::Image&& Img);
    ~Image();

    int GetWidth() const;
    int GetHeight() const;
    int GetNumChannels() const;

    void GetPixel(int i, int j, 
                  unsigned char& p) const;
    void GetPixel(int i, int j, 
                  unsigned char& p, unsigned char& a) const;
    void GetPixel(int i, int j, 
                  unsigned char& r, unsigned char& g, unsigned char& b) const;
    void GetPixel(int i, int j, 
                  unsigned char& r, unsigned char& g, unsigned char& b, unsigned char& a) const;

    void SetPixel(int i, int j, 
                  unsigned char p);
    void SetPixel(int i, int j, 
                  unsigned char p, unsigned char a);
    void SetPixel(int i, int j, 
                  unsigned char r, unsigned char g, unsigned char b);
    void SetPixel(int i, int j, 
                  unsigned char r, unsigned char g, unsigned char b, unsigned char a);

    bool Export(const std::string& Filename) const;
};
    
} // namespace ifs
