#include "HiggsAnalysis/CombinedLimit/interface/HZZ4LRooPdfs.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

template <class Model>
struct Probe : Model {
    void check() const {
        // A bilinear surface is reproduced exactly up to rounding. In the
        // outer half-bins its value is held at the first or last centre.
        double table[7][5];
        for (int i = 0; i < 7; ++i)
            for (int j = 0; j < 5; ++j)
                table[i][j] = (400. + 100. * i) * (j + 1) / 5.;

        for (double mass : {350., 400., 451., 600., 993., 1000., 1049.}) {
            for (double coupling : {0.1, 0.2, 0.37, 0.6, 0.91, 1., std::nextafter(1., 2.), 1.05, 1.099}) {
                double expected = std::clamp(mass, 400., 1000.) * std::clamp(coupling, 0.2, 1.);
                double actual = this->interpolateMatrix(table, mass, coupling);
                if (!(std::abs(actual - expected) < 1.e-10))
                    throw std::runtime_error("Unexpected high-mass interpolation");
            }
        }
    }
};

int main() {
    Probe<RooCPSHighMassGGH>().check();
    Probe<RooCPSHighMassGGHNoInterf>().check();
    Probe<RooBWHighMassGGH>().check();
    Probe<RooCPSHighMassVBF>().check();
    Probe<RooCPSHighMassVBFNoInterf>().check();
}
