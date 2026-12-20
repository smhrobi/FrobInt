// G(a1,...,an; x) with libginac directly.  usage: gpl digits reps x a1 a2 ... an   (numbers as text, e.g. -1/3, 1/4+I/3)
#include <ginac/ginac.h>
#include <ctime>
#include <iostream>
#include <cstdlib>
using namespace GiNaC;
int main(int argc, char** argv) {
    Digits = std::atoi(argv[1]);
    int reps = std::atoi(argv[2]);
    parser reader;
    ex x = reader(argv[3]);
    lst a;
    for (int i = 4; i < argc; ++i) a.append(reader(argv[i]));
    double best = 1e99;
    ex v;
    for (int r = 0; r < reps; ++r) {
        std::clock_t c0 = std::clock();
        v = G(a, x).evalf();
        double cpu = double(std::clock() - c0) / CLOCKS_PER_SEC;
        if (cpu < best) best = cpu;
    }
    std::cout << v << "\n" << best * 1e3 << std::endl;
    return 0;
}
