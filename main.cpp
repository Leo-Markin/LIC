// ===========================================================================
//
//  Режимы работы:
//    lic                       — сгенерировать полный набор изображений для
//                                отчёта в каталог images/ (режим по умолчанию);
//    lic --all [каталог]       — то же, с указанием каталога вывода;
//    lic --field F --kernel K --step H --len L --out FILE.bmp
//                              — построить одно изображение с заданными
//                                параметрами.
//
//  Допустимые значения:
//    F (поле)  : vortex | source | sink | saddle | spiral | uniform
//    K (ядро)  : box | triangle | gauss
//    H (шаг)   : вещественное число > 0 (в пикселях)
//    L (длина) : вещественное число > 0 (половина длины ядра, в пикселях)
//
//  Сборка:  g++ -O2 -std=c++17 src/main.cpp -o build/lic.exe
// ===========================================================================
#include "image.h"
#include "field.h"
#include "kernel.h"
#include "lic.h"

#include <iostream>
#include <memory>
#include <string>
#include <map>
#include <chrono>
#include <cmath>

static const int    IMG_SIZE  = 512;
static const double RANGE     = 1.0;
static const unsigned NOISE_SEED = 2024;

// Создание поля по его имени.
static std::unique_ptr<VectorField> makeField(const std::string& name) {
    if (name == "vortex")  return std::make_unique<Vortex>(1.0);
    if (name == "source")  return std::make_unique<SourceSink>(1.0);
    if (name == "sink")    return std::make_unique<SourceSink>(-1.0);
    if (name == "saddle")  return std::make_unique<Saddle>(1.0);
    if (name == "spiral")  return std::make_unique<VortexSource>(0.6, 1.0);
    if (name == "uniform") return std::make_unique<UniformFlow>(1.0, 0.5);
    return nullptr;
}

static KernelType parseKernel(const std::string& k) {
    if (k == "box")      return KernelType::Box;
    if (k == "triangle") return KernelType::Triangle;
    return KernelType::Gauss;
}

static void renderLIC(const VectorField& field, const Domain& dom,
                      const Image& noise, const LicParams& prm,
                      const std::string& path, bool verbose = true) {
    Image img = computeLIC(field, dom, noise, prm, verbose);
    img.normalizeContrast();
    bmp::save(path, img);

    std::string basePath = path;
    if (basePath.size() > 4 && basePath.substr(basePath.size() - 4) == ".bmp") {
        basePath = basePath.substr(0, basePath.size() - 4);
    }

    ColorImage col = colorizeByMagnitude(img, field, dom);
    bmp::save(basePath + "_color.bmp", col);

    ColorImage arr = drawArrowField(field, dom, 32);
    bmp::save(basePath + "_arrows.bmp", arr);

    if (verbose) {
        std::cout << "  -> " << path << "\n";
        std::cout << "  -> " << basePath << "_color.bmp\n";
        std::cout << "  -> " << basePath << "_arrows.bmp\n";
    }
}

static void generateAll(const std::string& outDir) {
    Domain dom(IMG_SIZE, IMG_SIZE, RANGE);
    Image  noise = makeWhiteNoise(IMG_SIZE, IMG_SIZE, NOISE_SEED);

    bmp::save(outDir + "/noise.bmp", noise);
    std::cout << "Saved input noise texture.\n";

    const std::vector<std::string> fields = {"vortex", "source", "saddle", "spiral"};

    LicParams base; base.kernel = KernelType::Gauss; base.stepLength = 1.0; base.kernelLength = 20.0;
    for (const auto& fn : fields) {
        auto f = makeField(fn);
        std::cout << "Field: " << fn << "\n";
        Image img = computeLIC(*f, dom, noise, base, true);
        img.normalizeContrast();
        bmp::save(outDir + "/lic_" + fn + ".bmp", img);
        std::cout << "  -> lic_" << fn << ".bmp\n";

        ColorImage col = colorizeByMagnitude(img, *f, dom);
        bmp::save(outDir + "/color_" + fn + ".bmp", col);

        ColorImage arr = drawArrowField(*f, dom, 32);
        bmp::save(outDir + "/arrows_" + fn + ".bmp", arr);
    }

    {
        auto f = makeField("vortex");
        std::cout << "Kernel comparison (vortex):\n";
        for (KernelType k : {KernelType::Box, KernelType::Triangle, KernelType::Gauss}) {
            LicParams p = base; p.kernel = k;
            renderLIC(*f, dom, noise, p, outDir + "/kernel_" + kernelName(k) + ".bmp");
        }
    }

    {
        auto f = makeField("vortex");
        std::cout << "Kernel length sweep (vortex):\n";
        for (double L : {5.0, 10.0, 20.0, 40.0}) {
            LicParams p = base; p.kernelLength = L;
            std::string tag = std::to_string((int)L);
            renderLIC(*f, dom, noise, p, outDir + "/klen_" + tag + ".bmp");
        }
    }

    {
        auto f = makeField("vortex");
        std::cout << "Step length sweep (vortex):\n";
        std::map<std::string, double> steps = {
            {"0p5", 0.5}, {"1", 1.0}, {"2", 2.0}, {"4", 4.0}, {"8", 8.0}};
        for (auto& kv : steps) {
            LicParams p = base; p.stepLength = kv.second;
            renderLIC(*f, dom, noise, p, outDir + "/step_" + kv.first + ".bmp");
        }
    }

    std::cout << "\nDone. All images written to '" << outDir << "'.\n";
}

static double coherence(const Image& img, const VectorField& field, const Domain& dom) {
    double num = 0.0, den = 0.0;
    for (int y = 1; y < dom.height - 1; ++y)
        for (int x = 1; x < dom.width - 1; ++x) {
            double wx, wy; dom.toWorld(x, y, wx, wy);
            double rx = wx, ry = wy;
            if (rx * rx + ry * ry < 0.02) continue;

            Vec2 d = field.direction(wx, wy);
            if (d.x == 0.0 && d.y == 0.0) continue;
            double tx = d.x, ty = -d.y;
            double nx = -ty, ny = tx;

            double gx = (img.at(x + 1, y) - img.at(x - 1, y)) * 0.5;
            double gy = (img.at(x, y + 1) - img.at(x, y - 1)) * 0.5;
            double gm = std::sqrt(gx * gx + gy * gy);
            if (gm < 1e-6) continue;

            double align = std::fabs((gx * nx + gy * ny) / gm);
            num += align * gm;
            den += gm;
        }
    return den > 0.0 ? num / den : 0.0;
}

static double contrast(const Image& img) {
    double mean = 0.0;
    for (float v : img.data) mean += v;
    mean /= img.data.size();
    double var = 0.0;
    for (float v : img.data) var += (v - mean) * (v - mean);
    return std::sqrt(var / img.data.size());
}

static void runMeasurements() {
    Domain dom(IMG_SIZE, IMG_SIZE, RANGE);
    Image  noise = makeWhiteNoise(IMG_SIZE, IMG_SIZE, NOISE_SEED);
    Vortex field(1.0);

    auto bench = [&](LicParams p) {
        auto t0 = std::chrono::high_resolution_clock::now();
        Image img = computeLIC(field, dom, noise, p, false);
        auto t1 = std::chrono::high_resolution_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        double A  = coherence(img, field, dom);
        img.normalizeContrast();
        double C  = contrast(img);
        return std::make_tuple(ms, A, C);
    };

    std::cout << "\n=== Зависимость от длины ядра L (поле: вихрь, ядро: gauss, h=1) ===\n";
    std::cout << "L\tшагов/стор.\tсогласован.A\tконтраст\tвремя,мс\n";
    for (double L : {5.0, 10.0, 20.0, 30.0, 40.0, 60.0}) {
        LicParams p; p.kernel = KernelType::Gauss; p.stepLength = 1.0; p.kernelLength = L;
        auto [ms, A, C] = bench(p);
        std::cout << (int)L << "\t" << (int)(L / 1.0) << "\t\t"
                  << A << "\t" << C << "\t\t" << (int)ms << "\n";
    }

    std::cout << "\n=== Зависимость от шага интегрирования h (поле: вихрь, ядро: gauss, L=20) ===\n";
    std::cout << "h\tшагов/стор.\tсогласован.A\tконтраст\tвремя,мс\n";
    for (double h : {0.25, 0.5, 1.0, 2.0, 4.0, 8.0}) {
        LicParams p; p.kernel = KernelType::Gauss; p.stepLength = h; p.kernelLength = 20.0;
        auto [ms, A, C] = bench(p);
        std::cout << h << "\t" << (int)(20.0 / h) << "\t\t"
                  << A << "\t" << C << "\t\t" << (int)ms << "\n";
    }

    std::cout << "\n=== Сравнение ядер свёртки (поле: вихрь, L=20, h=1) ===\n";
    std::cout << "ядро\t\tсогласован.A\tконтраст\tвремя,мс\n";
    for (KernelType k : {KernelType::Box, KernelType::Triangle, KernelType::Gauss}) {
        LicParams p; p.kernel = k; p.stepLength = 1.0; p.kernelLength = 20.0;
        auto [ms, A, C] = bench(p);
        std::cout << kernelName(k) << "\t\t" << A << "\t" << C << "\t\t" << (int)ms << "\n";
    }
}

static std::string getArg(int argc, char** argv, const std::string& key,
                          const std::string& def) {
    for (int i = 1; i < argc - 1; ++i)
        if (key == argv[i]) return argv[i + 1];
    return def;
}
static bool hasFlag(int argc, char** argv, const std::string& key) {
    for (int i = 1; i < argc; ++i) if (key == argv[i]) return true;
    return false;
}

int main(int argc, char** argv) {
    std::cout << "LIC: визуализация 2D векторных полей методом линейной "
                 "интегральной свёртки\n";

    if (hasFlag(argc, argv, "--field")) {
        std::string fname = getArg(argc, argv, "--field", "vortex");
        std::string kname = getArg(argc, argv, "--kernel", "gauss");
        double h = std::stod(getArg(argc, argv, "--step", "1.0"));
        double L = std::stod(getArg(argc, argv, "--len",  "20.0"));
        std::string out = getArg(argc, argv, "--out", "lic_out.bmp");

        auto f = makeField(fname);
        if (!f) { std::cerr << "Unknown field: " << fname << "\n"; return 1; }

        Domain dom(IMG_SIZE, IMG_SIZE, RANGE);
        Image  noise = makeWhiteNoise(IMG_SIZE, IMG_SIZE, NOISE_SEED);
        LicParams prm; prm.kernel = parseKernel(kname); prm.stepLength = h; prm.kernelLength = L;

        std::cout << "Field=" << fname << " kernel=" << kname
                  << " step=" << h << " len=" << L << "\n";
        renderLIC(*f, dom, noise, prm, out);
        return 0;
    }

    if (hasFlag(argc, argv, "--measure")) {
        runMeasurements();
        return 0;
    }

    std::string outDir = "images";
    if (hasFlag(argc, argv, "--all")) outDir = getArg(argc, argv, "--all", "images");
    generateAll(outDir);
    return 0;
}
