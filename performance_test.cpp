#include <flatbush.h>
#include <random>
#include <iostream>
#include <chrono>
#include <vector>

template<typename Func>
void MeasureTime(const std::string &name, Func func) {
    auto start = std::chrono::high_resolution_clock::now();
    func();
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double, std::milli> duration = end - start;
    std::cout << name << " run time: " << duration.count() / 1000.0 << " s" << std::endl;
}

#define TIME_IT(name, stmt) MeasureTime(name, [&](){ stmt; })

void test_search(FlatBush<double> &fb) {
    double w = 50;
    auto res = fb.Search(-w, -w, -w, w, w, w);
}

void test_hilbertcurve_rtree() {
    constexpr int N = 800000;
    constexpr double L = -10000.0;
    constexpr double R = 10000.0;

    std::mt19937_64 rng(std::random_device{}());
    std::uniform_real_distribution<double> dist(L, R);
    struct Point {
        double x, y, z;
    };
    std::vector<Point> pts;
    for (int i = 0; i < N; ++i) {
        double x = dist(rng);
        double y = dist(rng);
        double z = dist(rng);
        pts.push_back({x, y, z});
    }
    FlatBush<double> fb;
    for (auto &[x, y, z]: pts) {
        fb.Add(x, y, z, x, y, z);
    }
    fb.Finish();
    TIME_IT(" func", test_search(fb));
}

int main() {
    test_hilbertcurve_rtree();
}