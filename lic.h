#ifndef LIC_CORE_H
#define LIC_CORE_H

#include "image.h"
#include "field.h"
#include "kernel.h"
#include <cmath>
#include <iostream>

struct LicParams {
    double     stepLength = 1.0;
    double     kernelLength = 20.0;
    KernelType kernel = KernelType::Gauss;
};

inline void integrateOneSide(const VectorField& field, const Domain& dom,
                             const Image& noise, const LicParams& prm,
                             double px, double py, int sign,
                             double& accum, double& wsum) {
    double h     = prm.stepLength;
    int    steps = static_cast<int>(prm.kernelLength / h);

    double cx = px, cy = py;
    double s  = 0.0;

    for (int i = 0; i < steps; ++i) {
        double wx, wy;
        dom.toWorld(cx, cy, wx, wy);
        Vec2 d = field.direction(wx, wy);
        if (d.x == 0.0 && d.y == 0.0) break;   // попали в особую точку

        double dirX =  d.x * sign;
        double dirY = -d.y * sign;

        // Шаг метода Эйлера вдоль линии тока.
        cx += dirX * h;
        cy += dirY * h;
        s  += h;

        if (cx < 0 || cy < 0 || cx > dom.width - 1 || cy > dom.height - 1)
            break;

        double w = kernelWeight(prm.kernel, s, prm.kernelLength);
        if (w <= 0.0) continue;

        accum += w * noise.sampleBilinear(static_cast<float>(cx),
                                          static_cast<float>(cy));
        wsum  += w;
    }
}

inline Image computeLIC(const VectorField& field, const Domain& dom,
                        const Image& noise, const LicParams& prm,
                        bool verbose = false) {
    Image out(dom.width, dom.height);

    for (int y = 0; y < dom.height; ++y) {
        for (int x = 0; x < dom.width; ++x) {
            double w0 = kernelWeight(prm.kernel, 0.0, prm.kernelLength);
            double accum = w0 * noise.at(x, y);
            double wsum  = w0;

            integrateOneSide(field, dom, noise, prm, x, y, +1, accum, wsum);
            integrateOneSide(field, dom, noise, prm, x, y, -1, accum, wsum);

            out.at(x, y) = (wsum > 0.0) ? static_cast<float>(accum / wsum)
                                        : noise.at(x, y);
        }
        if (verbose && (y % 64 == 0))
            std::cout << "  LIC " << field.name() << ": row "
                      << y << "/" << dom.height << "\r" << std::flush;
    }
    if (verbose) std::cout << "                                        \r";
    return out;
}

inline ColorImage colorizeByMagnitude(const Image& lic, const VectorField& field,
                                       const Domain& dom) {
    // Оценка максимума модуля скорости для нормировки цвета.
    double vmax = 1e-9;
    for (int y = 0; y < dom.height; ++y)
        for (int x = 0; x < dom.width; ++x) {
            double wx, wy; dom.toWorld(x, y, wx, wy);
            vmax = std::max(vmax, field.magnitude(wx, wy));
        }

    ColorImage img(dom.width, dom.height);
    for (int y = 0; y < dom.height; ++y)
        for (int x = 0; x < dom.width; ++x) {
            double wx, wy; dom.toWorld(x, y, wx, wy);
            double m = field.magnitude(wx, wy) / vmax;
            m = std::min(1.0, std::sqrt(m));
            double r = std::min(1.0, std::max(0.0, 1.5 * m - 0.2));
            double g = std::min(1.0, std::max(0.0, 1.0 - std::abs(m - 0.5) * 2.0));
            double b = std::min(1.0, std::max(0.0, 1.0 - 1.5 * m));
            double l = lic.at(x, y) / 255.0;
            double shade = 0.35 + 0.65 * l;
            img.set(x, y,
                    static_cast<unsigned char>(r * shade * 255),
                    static_cast<unsigned char>(g * shade * 255),
                    static_cast<unsigned char>(b * shade * 255));
        }
    return img;
}

inline ColorImage drawArrowField(const VectorField& field, const Domain& dom,
                                 int gridStep = 32) {
    ColorImage img(dom.width, dom.height, 255);

    double vmax = 1e-9;
    for (int gy = gridStep / 2; gy < dom.height; gy += gridStep)
        for (int gx = gridStep / 2; gx < dom.width; gx += gridStep) {
            double wx, wy; dom.toWorld(gx, gy, wx, wy);
            vmax = std::max(vmax, field.magnitude(wx, wy));
        }

    double arrow = gridStep * 0.42;                 // максимальная длина стрелки
    for (int gy = gridStep / 2; gy < dom.height; gy += gridStep) {
        for (int gx = gridStep / 2; gx < dom.width; gx += gridStep) {
            double wx, wy; dom.toWorld(gx, gy, wx, wy);
            Vec2 v = field.velocity(wx, wy);
            double m = std::sqrt(v.x * v.x + v.y * v.y);
            if (m < 1e-9) continue;
            double scale = arrow * std::min(1.0, std::sqrt(m / vmax)) / m;
            double ex = gx + v.x * scale;
            double ey = gy - v.y * scale;           

            img.drawLine(gx, gy, (int)ex, (int)ey, 20, 20, 160);

            // Наконечник стрелки.
            double ang = std::atan2(ey - gy, ex - gx);
            double ah  = arrow * 0.35;
            for (double da : {2.6, -2.6}) {
                int hx = (int)(ex + ah * std::cos(ang + da));
                int hy = (int)(ey + ah * std::sin(ang + da));
                img.drawLine((int)ex, (int)ey, hx, hy, 20, 20, 160);
            }
        }
    }
    return img;
}

#endif // LIC_CORE_H
