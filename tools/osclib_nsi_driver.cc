// OscLib reference probabilities without ROOT. PMNS_NSI is the class that does the physics inside
// OscCalcPMNS_NSI and needs only two source files.
//
//   git clone https://github.com/cafana/OscLib
//   g++ -std=c++17 -O2 -IOscLib tools/osclib_nsi_driver.cc \
//       OscLib/OscLib/PMNS_NSI.cxx OscLib/OscLib/PMNSOpt.cxx -o osclib_nsi_driver
//   python tools/make_osclib_reference.py ./osclib_nsi_driver
//
// stdin, per line:  E L rho anti(+1/-1) th12 th13 th23 dm21 dm32 dcp
//                   ee emu etau mumu mutau tautau d_emu d_etau d_mutau
// stdout, per line: P(a->b) for a = e,mu,tau and b = e,mu,tau
#include "OscLib/PMNS_NSI.h"
#include <cstdio>

int main() {
  double v[19];
  while (true) {
    for (int i = 0; i < 19; i++)
      if (scanf("%lf", &v[i]) != 1) return 0;
    for (int a = 0; a < 3; a++) {
      osc::PMNS_NSI p;
      p.SetMix(v[4], v[6], v[5], v[9]);  // th12, th23, th13, dcp
      p.SetDeltaMsqrs(v[7], v[8]);
      p.SetNSI(v[10], v[11], v[12], v[13], v[14], v[15], v[16], v[17], v[18]);
      p.ResetToFlavour(a);
      p.PropMatter(v[1], v[0], v[2] * 0.5, (int)v[3]);
      printf("%.17g %.17g %.17g ", p.P(0), p.P(1), p.P(2));
    }
    printf("\n");
  }
}
