// Calibration injection on a DC-RSD read out by FAST3-like amplifiers.
// All 16 electrodes are connected to ground through R_in; a unit AC current (the
// calibration charge through the test capacitance) is injected into electrode 1 (corner),
// 2 (edge) or 6 (inner). For each frequency: |I_k| collected by every amplifier, the
// fraction lost to the back plane, and the apparent gain G0*|I_own| (G0 = gain without
// sensor). Single-frequency picture: the calibration pulse spectrum and the FAST3 transfer
// function are not folded in.
// Electrode numbering: k = 4*r + c + 1, position (r*p, c*p), r,c = 0..3.
// Usage: root -l -q 'RunCalibInjection.C'      (defaults: trench, R_sq 800, R_in 100 Ohm)
#include "DCRSD_SurfaceSimulator.c"

void RunCalibInjection(double rsheet = 800, double rin = 100, double gain0 = 12.0,
                       double thick = 50, int ndiv = 100) {
    RSDStripPanel *p = new RSDStripPanel();
    p->SetGridDivisions(ndiv);
    const std::vector<int> drives = {1, 2, 6};
    const char *dname[] = {"corner (1)", "edge (2)", "inner (6)"};
    const std::vector<double> freqs = {1e6, 1e8, 2e8, 3e8, 4e8};
    for (double pitch : {300., 500., 1000.}) {
        p->ConfigureForCheck(pitch, 1, rsheet, thick, rin);
        printf("\n######## pitch %.0f um, trench, R_sq %.0f Ohm/sq, R_in %.0f Ohm (all 16 electrodes)\n",
               pitch, rsheet, rin);
        for (double f : freqs) {
            std::vector<std::vector<double>> re, im;
            if (!p->ACPadCurrents(drives, f, re, im)) { printf("f = %g FAILED\n", f); continue; }
            for (size_t d = 0; d < drives.size(); d++) {
                double a[17], sumR = 0, sumI = 0;
                for (int k = 1; k <= 16; k++) {
                    a[k] = std::hypot(re[d][k], im[d][k]);
                    sumR += re[d][k]; sumI += im[d][k];
                }
                const double lost = std::hypot(1.0 - sumR, -sumI);   // current to the back plane
                printf("f %5.0f MHz  inject %-10s own %.3f -> %5.2f mV/fC | back plane %.3f | |I_k|:",
                       f*1e-6, dname[d], a[drives[d]], gain0*a[drives[d]], lost);
                for (int k = 1; k <= 16; k++) printf(" %d:%.3f", k, a[k]);
                printf("\n");
            }
        }
    }
}
