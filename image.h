#ifndef LIC_IMAGE_H
#define LIC_IMAGE_H

#include <vector>
#include <string>
#include <fstream>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <random>

class Image {
public:
    int width  = 0;
    int height = 0;
    std::vector<float> data;            // размер width*height, доступ [y*width + x]

    Image() = default;
    Image(int w, int h, float fill = 0.0f)
        : width(w), height(h), data(static_cast<size_t>(w) * h, fill) {}

    inline float& at(int x, int y)             { return data[static_cast<size_t>(y) * width + x]; }
    inline float  at(int x, int y) const       { return data[static_cast<size_t>(y) * width + x]; }

    float sampleBilinear(float fx, float fy) const {
        if (fx < 0)            fx = 0;
        if (fy < 0)            fy = 0;
        if (fx > width  - 1.0f) fx = width  - 1.0f;
        if (fy > height - 1.0f) fy = height - 1.0f;

        int x0 = static_cast<int>(fx);
        int y0 = static_cast<int>(fy);
        int x1 = std::min(x0 + 1, width  - 1);
        int y1 = std::min(y0 + 1, height - 1);
        float tx = fx - x0;
        float ty = fy - y0;

        float v00 = at(x0, y0), v10 = at(x1, y0);
        float v01 = at(x0, y1), v11 = at(x1, y1);
        float a = v00 * (1 - tx) + v10 * tx;
        float b = v01 * (1 - tx) + v11 * tx;
        return a * (1 - ty) + b * ty;
    }

    void normalizeContrast(float lowPct = 0.5f, float highPct = 99.5f) {
        std::vector<float> sorted = data;
        std::sort(sorted.begin(), sorted.end());
        size_t n  = sorted.size();
        float lo = sorted[static_cast<size_t>(lowPct  / 100.0f * (n - 1))];
        float hi = sorted[static_cast<size_t>(highPct / 100.0f * (n - 1))];
        if (hi - lo < 1e-6f) hi = lo + 1.0f;
        for (float& v : data) {
            float t = (v - lo) / (hi - lo);
            v = std::min(1.0f, std::max(0.0f, t)) * 255.0f;
        }
    }
};

class ColorImage {
public:
    int width  = 0;
    int height = 0;
    std::vector<unsigned char> data;     // размер width*height*3 (R,G,B)

    ColorImage() = default;
    ColorImage(int w, int h, unsigned char fill = 0)
        : width(w), height(h), data(static_cast<size_t>(w) * h * 3, fill) {}

    inline void set(int x, int y, unsigned char r, unsigned char g, unsigned char b) {
        if (x < 0 || y < 0 || x >= width || y >= height) return;
        size_t i = (static_cast<size_t>(y) * width + x) * 3;
        data[i] = r; data[i + 1] = g; data[i + 2] = b;
    }

    static ColorImage fromGray(const Image& g) {
        ColorImage c(g.width, g.height);
        for (int y = 0; y < g.height; ++y)
            for (int x = 0; x < g.width; ++x) {
                unsigned char v = static_cast<unsigned char>(
                    std::min(255.0f, std::max(0.0f, g.at(x, y))));
                c.set(x, y, v, v, v);
            }
        return c;
    }

    void drawLine(int x0, int y0, int x1, int y1,
                  unsigned char r, unsigned char g, unsigned char b) {
        int dx = std::abs(x1 - x0), dy = -std::abs(y1 - y0);
        int sx = x0 < x1 ? 1 : -1, sy = y0 < y1 ? 1 : -1;
        int err = dx + dy;
        while (true) {
            set(x0, y0, r, g, b);
            if (x0 == x1 && y0 == y1) break;
            int e2 = 2 * err;
            if (e2 >= dy) { err += dy; x0 += sx; }
            if (e2 <= dx) { err += dx; y0 += sy; }
        }
    }
};

namespace bmp {

inline void writeUint16(std::ofstream& f, uint16_t v) {
    f.put(static_cast<char>(v & 0xFF));
    f.put(static_cast<char>((v >> 8) & 0xFF));
}
inline void writeUint32(std::ofstream& f, uint32_t v) {
    f.put(static_cast<char>(v & 0xFF));
    f.put(static_cast<char>((v >> 8)  & 0xFF));
    f.put(static_cast<char>((v >> 16) & 0xFF));
    f.put(static_cast<char>((v >> 24) & 0xFF));
}

inline bool writeRGB(const std::string& path, int w, int h,
                     const std::vector<unsigned char>& rgb) {
    std::ofstream f(path, std::ios::binary);
    if (!f) return false;

    int rowSize  = (w * 3 + 3) & ~3;        // длина строки кратна 4 байтам
    int dataSize = rowSize * h;
    int fileSize = 54 + dataSize;

    f.put('B'); f.put('M');
    writeUint32(f, fileSize);
    writeUint32(f, 0);
    writeUint32(f, 54);                   

    writeUint32(f, 40);
    writeUint32(f, static_cast<uint32_t>(w));
    writeUint32(f, static_cast<uint32_t>(h));
    writeUint16(f, 1);                        
    writeUint16(f, 24);                       
    writeUint32(f, 0);                        
    writeUint32(f, static_cast<uint32_t>(dataSize));
    writeUint32(f, 2835);                     
    writeUint32(f, 2835);
    writeUint32(f, 0);
    writeUint32(f, 0);

    std::vector<unsigned char> row(rowSize, 0);
    for (int y = h - 1; y >= 0; --y) {        
        for (int x = 0; x < w; ++x) {
            size_t src = (static_cast<size_t>(y) * w + x) * 3;
            // BMP хранит цвет в порядке B, G, R
            row[x * 3 + 0] = rgb[src + 2];
            row[x * 3 + 1] = rgb[src + 1];
            row[x * 3 + 2] = rgb[src + 0];
        }
        f.write(reinterpret_cast<char*>(row.data()), rowSize);
    }
    return true;
}

inline bool save(const std::string& path, const Image& img) {
    std::vector<unsigned char> rgb(static_cast<size_t>(img.width) * img.height * 3);
    for (size_t i = 0; i < static_cast<size_t>(img.width) * img.height; ++i) {
        unsigned char v = static_cast<unsigned char>(
            std::min(255.0f, std::max(0.0f, img.data[i])));
        rgb[i * 3 + 0] = v; rgb[i * 3 + 1] = v; rgb[i * 3 + 2] = v;
    }
    return writeRGB(path, img.width, img.height, rgb);
}

inline bool save(const std::string& path, const ColorImage& img) {
    return writeRGB(path, img.width, img.height, img.data);
}

} // namespace bmp


inline Image makeWhiteNoise(int w, int h, unsigned int seed = 12345) {
    Image img(w, h);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> dist(0.0f, 255.0f);
    for (auto& v : img.data) v = dist(rng);
    return img;
}

#endif // LIC_IMAGE_H
