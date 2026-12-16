// Small-signal input admittance of a DC-RSD electrode, Y(f) = G(f) + j 2 pi f C(f).
// Electrode 6 (corner of the central pixel) is driven; its R_in is removed, the other 15
// electrodes are connected to ground through R_in (the neighbouring amplifiers).
// For each pitch, structure and R_in of the neighbours: G and C at log-spaced
// frequencies, plus the static limits (G0, C0) and the geometric capacitance of one
// pixel area, eps*p^2/d. Output: text table on stdout and ACScan_nd<ndiv>[_1GHz].root (TGraphs).
// structure: 0 = no structure (bare surface), 1 = trench, 2 = resistive strip (rstrip total).
// Usage: root -l -q 'RunACScan.C'                 (full scan)
//        root -l -q 'RunACScan.C(1)'              (quick test: p = 500, trench, 50 Ohm)
//        root -l -q 'RunACScan.C(2)'              (all configurations at 1 GHz)
// Grid: ndiv = 50 is ~4x faster than the default 100; G and C at 1 GHz differ by 3-5%.
#include "DCRSD_SurfaceSimulator.c"
#include <TStopwatch.h>

void RunACScan(int quick = 0, double rsheet = 1000, double thick = 50, double rstrip = 1000,
               int ndiv = 100) {
    RSDStripPanel *p = new RSDStripPanel();
    p->SetGridDivisions(ndiv);
    const double epsF = 8.854e-12*11.7;
    std::vector<double> pitches = {300., 500., 1000.};
    std::vector<int> structs = {1, 0, 2};
    std::vector<double> rins = {1., 50., 1e9};
    std::vector<double> freqs;
    for (double lf = 5; lf <= 10.51; lf += 0.25) freqs.push_back(std::pow(10., lf));
    if (quick == 1) { pitches = {500.}; structs = {1}; rins = {50.}; freqs = {1e6, 1e9}; }
    if (quick == 2) freqs = {1e9};          // all configurations, 1 GHz only (fine grid table)
    const char *sname[] = {"bare", "trench", "strip"};
    TFile *fo = (quick == 1) ? nullptr
              : TFile::Open(TString::Format("ACScan_nd%d%s.root", ndiv, quick == 2 ? "_1GHz" : ""), "RECREATE");
    for (double pitch : pitches)
        for (int st : structs)
            for (double rin : rins) {
                p->ConfigureForCheck(pitch, st, rsheet, thick, rin, rstrip);
                const double Cgeo = epsF*pitch*pitch*1e-12/(thick*1e-6);
                double G0, C0;
                p->StaticCapacitance(6, G0, C0);
                printf("\n# pitch %4.0f um  %-6s  R_in(neighbours) %-7g Ohm  Cgeo = eps p^2/d = %.3f pF  "
                       "static: G0 = %.3f mS (R0 = %.1f Ohm), C0 = %.3f pF (C0/Cgeo = %.3f)\n",
                       pitch, sname[st], rin, Cgeo*1e12, G0*1e3, 1/G0, C0*1e12, C0/Cgeo);
                printf("#   f [Hz]      G [mS]    C [pF]   C/Cgeo\n");
                TGraph gC, gG;
                for (double f : freqs) {
                    TStopwatch sw;
                    double G, C;
                    if (!p->ACAdmittance(6, f, G, C)) { printf("  %9.3g  FAILED\n", f); continue; }
                    printf("  %9.3g  %9.4f  %8.4f  %7.4f%s\n", f, G*1e3, C*1e12, C/Cgeo,
                           quick ? Form("   (%.1f s)", sw.RealTime()) : "");
                    gC.SetPoint(gC.GetN(), f, C*1e12);
                    gG.SetPoint(gG.GetN(), f, G*1e3);
                }
                if (fo) {
                    fo->cd();                   // the matrix cache changes gDirectory
                    TString key = TString::Format("p%.0f_%s_rin%g", pitch, sname[st], rin);
                    gC.SetTitle(key + ";f [Hz];C [pF]"); gC.Write("C_" + key);
                    gG.SetTitle(key + ";f [Hz];G [mS]"); gG.Write("G_" + key);
                    TVectorD v(4); v[0] = Cgeo*1e12; v[1] = C0*1e12; v[2] = G0*1e3; v[3] = pitch;
                    v.Write("static_" + key);
                }
            }
    if (fo) fo->Close();
}
