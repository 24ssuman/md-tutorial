// The MB-pol two-body polynomial (kcal/mol) with and without its switch, for mbx_reference.py.
//
// MBX applies the 4.5-6.5 A switch inside the polynomial routine.  To see the bare polynomial,
// make a copy of that routine with the switch moved to infinity, and link it to the installed MBX:
//
//   sed -e 's/^const double x2b_v9x::r2i = .*/const double x2b_v9x::r2i = 1.0e9;/' \
//       -e 's/^const double x2b_v9x::r2f = .*/const double x2b_v9x::r2f = 1.0e9;/' \
//       $MBX_HOME/src/potential/2b/x2b-v9x.cpp > x2b_noswitch.cpp
//   $CXX -std=c++17 -O2 -fopenmp -I. -I$MBX_HOME/src -I$MBX_HOME/src/potential/2b -I$MBX_HOME \
//       mbx_poly2b.cpp -L$MBX_HOME/lib -lmbx -Wl,-rpath,$MBX_HOME/lib -o poly2b
//
// Use the C++ compiler that built MBX.  Input: 18 numbers per dimer (O H H O H H, Angstrom).
#include <cstdio>

#include "potential/2b/x2b-v9x.h"  // the installed, switched polynomial

#undef X2B_V9X_H                  // let the header declare the class a second time,
#define x2b_v9x x2b_v9x_noswitch  // under another name, for the edited copy
#include "x2b_noswitch.cpp"
#undef x2b_v9x

int main() {
    double x[18];
    for (;;) {
        for (int i = 0; i < 18; ++i)
            if (std::scanf("%lf", &x[i]) != 1) return 0;
        std::printf("%.10f %.10f\n", x2o::x2b_v9x::eval(x, x + 9, 1), x2o::x2b_v9x_noswitch::eval(x, x + 9, 1));
    }
}
