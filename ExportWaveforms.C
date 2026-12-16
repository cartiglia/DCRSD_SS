// Waveforms of the four central electrodes from the transient model, for the Cramer-Rao study
// of the position and time resolution. Trench, R_in, pitch, sheet resistance and electrode
// radius as arguments. Hits on an nq x nq grid of the bottom-left quadrant of the central
// pixel (next to electrode E6), skipping hits within a + 2h of the electrode centre; for each
// hit also the four hits displaced by +-h in x and y (h = grid spacing), for the derivatives.
// Output: <outDir>/wf_<label>.txt, header "p h dt nsamp", then per hit one line
// "x y dx dy" (local coordinates of the central hit [um], displacement [um]) followed by
// four lines with the current [A per unit injected current] of E7 (TL), E11 (TR), E10 (BR),
// E6 (BL) sampled every dt.
// Usage: root -l -q 'ExportWaveforms.C("CR","500T",500,800,50,35,4)' < /dev/null
#include "DCRSD_SurfaceSimulator.c"

void ExportWaveforms(const char *outDir = "CR", const char *label = "500T", double pp = 500,
                     double rsh = 800, double rin = 50, double a = 35, int nq = 4, int nTest = -1) {
    gSystem->mkdir(outDir, kTRUE);
    RSDStripPanel *p = new RSDStripPanel();
    p->ConfigureForCheck(pp, 1, rsh, 50, rin);
    p->SetPadRadius(a);
    const double window = 5e-9, dt = 5e-12, h = pp/100.;
    const int nsamp = (int)(window/dt);
    const int pads[4] = {7, 11, 10, 6};
    std::ofstream o(TString::Format("%s/wf_%s%s.txt", outDir, label, nTest > 0 ? "_test" : "").Data());
    o << pp << " " << h << " " << dt << " " << nsamp << "\n";
    const double step = 0.5*pp/nq;
    const double dxs[5][2] = {{0, 0}, {h, 0}, {-h, 0}, {0, h}, {0, -h}};
    int done = 0;
    TStopwatch sw; sw.Start();
    for (int i = 0; i < nq; i++) for (int j = 0; j < nq; j++) {
        double xl = (i + 0.5)*step, yl = (j + 0.5)*step;
        if (std::hypot(xl, yl) < a + 2*h) continue;
        for (int d = 0; d < 5; d++) {
            if (nTest > 0 && done >= nTest) return;
            TGraph *gr[4];
            for (int q = 0; q < 4; q++) gr[q] = new TGraph();
            std::vector<double> peak, tpeak, area;
            p->TransientHit(pp + xl + dxs[d][0], pp + yl + dxs[d][1], window, dt, peak, tpeak, area, gr);
            // gr[q]: q = 0 E6, 1 E7, 2 E10, 3 E11 -> output order E7, E11, E10, E6
            const int ord[4] = {1, 3, 2, 0};
            o << xl << " " << yl << " " << dxs[d][0] << " " << dxs[d][1] << "\n";
            for (int q = 0; q < 4; q++) {
                TGraph *g = gr[ord[q]];
                for (int s = 0; s < g->GetN(); s++) o << g->GetY()[s] << (s + 1 < g->GetN() ? " " : "\n");
                delete g;
            }
            o.flush();
            done++;
            printf("WF %s hit (%.0f,%.0f) d%d  %.1f s\n", label, xl, yl, d, sw.RealTime()); sw.Continue();
            fflush(stdout);
        }
    }
}
