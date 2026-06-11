#ifndef LIC_FIELD_H
#define LIC_FIELD_H

#include <cmath>
#include <string>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Вектор скорости в точке.
struct Vec2 {
    double x = 0.0;
    double y = 0.0;
};

struct Domain {
    int    width, height;
    double xmin, xmax, ymin, ymax;

    Domain(int w, int h, double range = 1.0)
        : width(w), height(h), xmin(-range), xmax(range), ymin(-range), ymax(range) {}

    // Пиксель -> физические координаты.
    void toWorld(double px, double py, double& wx, double& wy) const {
        wx = xmin + (px / (width  - 1.0)) * (xmax - xmin);
        wy = ymax - (py / (height - 1.0)) * (ymax - ymin);   // инверсия оси Y
    }
    // Физические координаты -> пиксель.
    void toPixel(double wx, double wy, double& px, double& py) const {
        px = (wx - xmin) / (xmax - xmin) * (width  - 1.0);
        py = (ymax - wy) / (ymax - ymin) * (height - 1.0);
    }
};

class VectorField {
public:
    virtual ~VectorField() = default;
    virtual Vec2        velocity(double x, double y) const = 0;
    virtual std::string name() const = 0;

    Vec2 direction(double x, double y) const {
        Vec2 v = velocity(x, y);
        double m = std::sqrt(v.x * v.x + v.y * v.y);
        if (m < 1e-9) return {0.0, 0.0};
        return {v.x / m, v.y / m};
    }
    double magnitude(double x, double y) const {
        Vec2 v = velocity(x, y);
        return std::sqrt(v.x * v.x + v.y * v.y);
    }
};


class Vortex : public VectorField {
    double gamma, x0, y0;
public:
    Vortex(double g = 1.0, double cx = 0.0, double cy = 0.0)
        : gamma(g), x0(cx), y0(cy) {}
    Vec2 velocity(double x, double y) const override {
        double dx = x - x0, dy = y - y0;
        double r2 = dx * dx + dy * dy + 1e-12;
        double k  = gamma / (2.0 * M_PI);
        return { -k * dy / r2, k * dx / r2 };
    }
    std::string name() const override { return "vortex"; }
};

class SourceSink : public VectorField {
    double q, x0, y0;
public:
    SourceSink(double qq = 1.0, double cx = 0.0, double cy = 0.0)
        : q(qq), x0(cx), y0(cy) {}
    Vec2 velocity(double x, double y) const override {
        double dx = x - x0, dy = y - y0;
        double r2 = dx * dx + dy * dy + 1e-12;
        double k  = q / (2.0 * M_PI);
        return { k * dx / r2, k * dy / r2 };
    }
    std::string name() const override { return q >= 0 ? "source" : "sink"; }
};

class VortexSource : public VectorField {
    double q, gamma, x0, y0;
public:
    VortexSource(double qq = 1.0, double g = 1.0, double cx = 0.0, double cy = 0.0)
        : q(qq), gamma(g), x0(cx), y0(cy) {}
    Vec2 velocity(double x, double y) const override {
        double dx = x - x0, dy = y - y0;
        double r2 = dx * dx + dy * dy + 1e-12;
        double kq = q     / (2.0 * M_PI);
        double kg = gamma / (2.0 * M_PI);
        return { (kq * dx - kg * dy) / r2,
                 (kq * dy + kg * dx) / r2 };
    }
    std::string name() const override { return "vortex_source"; }
};

class Saddle : public VectorField {
    double a, x0, y0;
public:
    Saddle(double aa = 1.0, double cx = 0.0, double cy = 0.0)
        : a(aa), x0(cx), y0(cy) {}
    Vec2 velocity(double x, double y) const override {
        return { a * (x - x0), -a * (y - y0) };
    }
    std::string name() const override { return "saddle"; }
};


class UniformFlow : public VectorField {
    double v0, alpha;
public:
    UniformFlow(double speed = 1.0, double angleRad = 0.0)
        : v0(speed), alpha(angleRad) {}
    Vec2 velocity(double, double) const override {
        return { v0 * std::cos(alpha), v0 * std::sin(alpha) };
    }
    std::string name() const override { return "uniform"; }
};

#endif // LIC_FIELD_H
