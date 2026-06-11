#ifndef LIC_KERNEL_H
#define LIC_KERNEL_H

#include <cmath>
#include <string>

enum class KernelType { Box, Triangle, Gauss };

inline std::string kernelName(KernelType k) {
    switch (k) {
        case KernelType::Box:      return "box";
        case KernelType::Triangle: return "triangle";
        case KernelType::Gauss:    return "gauss";
    }
    return "box";
}

inline double kernelWeight(KernelType type, double s, double L) {
    if (L <= 0.0) return 0.0;
    switch (type) {
        case KernelType::Box:
            return (s <= L) ? 1.0 : 0.0;

        case KernelType::Triangle:
            return (s <= L) ? (1.0 - s / L) : 0.0;

        case KernelType::Gauss: {
            double sigma = L / 3.0;
            return std::exp(-(s * s) / (2.0 * sigma * sigma));
        }
    }
    return 0.0;
}

#endif // LIC_KERNEL_H
