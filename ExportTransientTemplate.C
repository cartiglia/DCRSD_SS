// Transient (peak-amplitude) charge-sharing template for a test-beam sensor (referee item C3).
// Trench, electrode radius 35 um; pitch, sheet resistance and R_in as arguments. Hits on a
// coarse nq x nq grid of bin centres in one quadrant of the central pixel (the bottom-left
// one, next to electrode E6); the other quadrants follow by symmetry. For each hit the
// transient model (default pulse, d = 50 um, 5 ns window, dt = 5 ps) gives the peak amplitude
// and the area of the signal on the four central electrodes, normalised to their sum.
// Output: <outDir>/trtmpl_<label>.txt, header "nq p", then lines
// "x y peakTL peakTR peakBR peakBL areaTL areaTR areaBR areaBL" (x, y local to the pixel [um]).
// Usage: root -l -q 'ExportTransientTemplate.C("outDir","1000W15",1000,800,50,10)' < /dev/null
#include "DCRSD_SurfaceSimulator.c"

void ExportTransientTemplate(const char *outDir = "C3", const char *label = "1000W15",
                             double pp = 1000, double rsh = 800, double rin = 50, int nq = 10,
                             int nTest = -1) {
    gSystem->mkdir(outDir, kTRUE);
    RSDStripPanel *p = new RSDStripPanel();
    p->ConfigureForCheck(pp, 1, rsh, 50, rin);
    p->SetPadRadius(35);
    const double window = 5e-9, dt = 5e-12;
    const int ids[4] = {7, 11, 10, 6};   // TL, TR, BR, BL
    std::ofstream o(TString::Format("%s/trtmpl_%s%s.txt", outDir, label, nTest > 0 ? "_test" : "").Data());
    o << nq << " " << pp << "\n";
    const double step = 0.5*pp/nq;
    int done = 0;
    TStopwatch sw; sw.Start();
    for (int i = 0; i < nq; i++) for (int j = 0; j < nq; j++) {
        if (nTest > 0 && done >= nTest) break;
        double xl = (i + 0.5)*step, yl = (j + 0.5)*step;
        std::vector<double> peak, tpeak, area;
        p->TransientHit(pp + xl, pp + yl, window, dt, peak, tpeak, area);
        double sp = 0, sa = 0;
        for (int q = 0; q < 4; q++) { sp += peak[ids[q]]; sa += area[ids[q]]; }
        o << xl << " " << yl;
        for (int q = 0; q < 4; q++) o << " " << ((sp != 0) ? peak[ids[q]]/sp : -1);
        for (int q = 0; q < 4; q++) o << " " << ((sa != 0) ? area[ids[q]]/sa : -1);
        o << "\n"; o.flush();
        done++;
        printf("TRT %s hit %d/%d (%.0f,%.0f) %.1f s\n", label, done, nq*nq, xl, yl, sw.RealTime()); sw.Continue();
        fflush(stdout);
    }
}
