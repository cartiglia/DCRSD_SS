// Simulated charge-sharing templates for the test-beam sensors (referee item C3).
// Trench, electrode radius 35 um, R_in = 25, 50, 100 Ohm; for each sensor the pitch and
// the sheet resistance of the test-beam device (W3: 1500 Ohm/sq, W15: 800 Ohm/sq).
// Grid of nb x nb bins over the central pixel (bin centres), same binning as the
// test-beam templates (80 x 80 over [0, p]).
// Output: <outDir>/simtmpl_<sensor>_Rin<R>.txt, header "nb p", then lines
// "bx by fTL fTR fBR fBL" (fractions of the 4 central electrodes, TL = E7, TR = E11,
// BR = E10, BL = E6, i.e. the column order of the test-beam files); -1 where no charge
// is injected (trench, no gain layer).
// Usage: root -l -q 'ExportSimTemplates.C("outDir")' < /dev/null   (GUI needed: no -b)
#include "DCRSD_SurfaceSimulator.c"

void ExportSimTemplates(const char *outDir = "simtemplates", int nb = 80) {
    gSystem->mkdir(outDir, kTRUE);
    RSDStripPanel *p = new RSDStripPanel();
    struct Sen { const char *label; double pp, rsh; };
    Sen sens[4] = { {"500W15", 500, 800}, {"500W3", 500, 1500},
                    {"1000W15", 1000, 800}, {"300W3", 300, 1500} };
    const double rins[3] = {50, 25, 100};
    const int ids[4] = {7, 11, 10, 6};   // TL, TR, BR, BL
    p->SetPadRadius(35);
    for (auto &s : sens) for (double rin : rins) {
        p->ConfigureForCheck(s.pp, 1, s.rsh, 50, rin);
        p->SetPadRadius(35);
        std::ofstream o(TString::Format("%s/simtmpl_%s_Rin%.0f.txt", outDir, s.label, rin).Data());
        o << nb << " " << s.pp << "\n";
        const double step = s.pp/nb;
        for (int bx = 0; bx < nb; bx++) for (int by = 0; by < nb; by++) {
            double x = s.pp + (bx + 0.5)*step, y = s.pp + (by + 0.5)*step;
            std::vector<double> cur;
            double tot = p->StaticCurrents(x, y, cur);
            double s4 = 0; for (int q = 0; q < 4; q++) s4 += (tot > 0) ? cur[ids[q]] : 0;
            o << bx + 1 << " " << by + 1;
            for (int q = 0; q < 4; q++) o << " " << ((s4 > 0) ? cur[ids[q]]/s4 : -1.0);
            o << "\n";
        }
        printf("TMPL %s Rin=%.0f written\n", s.label, rin); fflush(stdout);
    }
}
