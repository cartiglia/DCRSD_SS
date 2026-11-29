// Robustness of the structure ranking (paper Sec. 15) against the detector parameters
// (referee request: sheet resistance, pitch, electrode radius, strip width,
// strip-to-electrode gap).
//
// Baseline: pitch 500 um, R_sheet 1000 Ohm/sq, electrode radius 30 um, strip width p/20,
// no strip-to-electrode gap. Each variant changes one parameter:
//   Rsh800, Rsh1500        sheet resistance 800 / 1500 Ohm/sq
//   P300, P1000            pitch 300 / 1000 um
//   A20, A50               electrode radius 20 / 50 um
//   W40, W10               strip width p/40 / p/10 (strips only; the strip sheet
//                          resistance is rescaled to keep the total pad-to-pad resistance)
//   G15, G30               strip ends 15 / 30 um from the electrode edge (strips only;
//                          strip sheet resistance unchanged)
// Structures: trench, no structure, strip with total resistance 500/1000/2000 Ohm
// (W40 and W10: 1000/2000 Ohm). R_in = 0 and 50 Ohm.
// For each case: central fraction (pixel centre, pixel side), template (chi2)
// reconstruction as in RunStructureScan.C (amplitude 50, noise 1, 5000 events,
// 50 x 50 templates) with sigma, nu of a Student's t fit and the RMS of the
// residuals; inter-electrode resistance (geometric).
// Output: one "ROB" line per case on stdout and <outDir>/Robustness.txt.
// Usage: root -l -q 'RunRobustness.C("outDir")' < /dev/null   (GUI needed: no -b)
#include "DCRSD_SurfaceSimulator.c"
#include <TH1D.h>
#include <TF1.h>
#include <TRandom3.h>

namespace rob {

double gPP = 500, gA = 30;
const double kAmp = 50, kNoise = 1;
const int    kNEvents = 5000, kNx = 50;
const int    pIDs[4] = {7, 11, 6, 10};

bool OnPad(double x, double y) {
    for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++)
        if (TMath::Hypot(x - r*gPP, y - c*gPP) <= gA) return true;
    return false;
}

void FitStudent(TH1D &h, double &sigma, double &nu) {
    double xlo = h.GetXaxis()->GetXmin(), xhi = h.GetXaxis()->GetXmax();
    h.Fit("gaus", "Q0");
    TF1 *g = h.GetFunction("gaus");
    double sig0 = g ? g->GetParameter(2) : gPP/20.0;
    TF1 f("fSt_r", "[0]/[2] * TMath::Student((x-[1])/[2], [3])", xlo, xhi);
    f.SetParameters(h.Integral("width"), 0.0, sig0, 3.0);
    f.SetParLimits(2, 1e-3, gPP); f.SetParLimits(3, 0.5, 200.0);
    h.Fit(&f, "RQ0");
    sigma = f.GetParameter(2); nu = f.GetParameter(3);
}

void BuildTemplates(RSDStripPanel *p, TH2D *t[4]) {
    double step = gPP/kNx;
    for (int q = 0; q < 4; q++) { t[q] = new TH2D(Form("rtmpl_%d_%d", q, gRandom->Integer(1000000)), "", kNx, 0, gPP, kNx, 0, gPP); t[q]->SetDirectory(0); }
    for (int bx = 0; bx < kNx; bx++) for (int by = 0; by < kNx; by++) {
        double x = gPP + (bx + 0.5)*step, y = gPP + (by + 0.5)*step;
        std::vector<double> cur;
        p->StaticCurrents(x, y, cur);
        double s4 = 0; for (int q = 0; q < 4; q++) s4 += cur[pIDs[q]];
        for (int q = 0; q < 4; q++) t[q]->SetBinContent(bx+1, by+1, (s4 > 0) ? cur[pIDs[q]]/s4 : 0);
    }
}

void TemplateReco(RSDStripPanel *p, TH2D *t[4], double &sigma, double &nu, double &rms) {
    TRandom3 rand(9871);
    TH1D h("hRob", "", 100, -0.4*gPP, 0.4*gPP);
    double s2 = 0; int nf = 0;
    for (int ev = 0; ev < kNEvents; ev++) {
        double x = gPP + rand.Rndm()*gPP, y = gPP + rand.Rndm()*gPP;
        if (OnPad(x, y)) continue;
        std::vector<double> cur;
        if (p->StaticCurrents(x, y, cur) <= 0) continue;
        double A[4], sum = 0;
        for (int q = 0; q < 4; q++) { A[q] = kAmp*cur[pIDs[q]] + rand.Gaus(0, kNoise); sum += A[q]; }
        for (int q = 0; q < 4; q++) A[q] /= sum;
        auto chi2 = [&](int bx, int by) {
            double c = 0;
            for (int q = 0; q < 4; q++) { double d = A[q] - t[q]->GetBinContent(bx, by); c += d*d; }
            return c;
        };
        double c0 = 1e9; int bxb = 1, byb = 1;
        for (int bx = 1; bx <= kNx; bx++) for (int by = 1; by <= kNx; by++) {
            double c = chi2(bx, by);
            if (c < c0) { c0 = c; bxb = bx; byb = by; }
        }
        double cm = (bxb > 1) ? chi2(bxb-1, byb) : c0, cp = (bxb < kNx) ? chi2(bxb+1, byb) : c0;
        double den = cm - 2*c0 + cp, dx = (den > 0) ? 0.5*(cm - cp)/den : 0;
        dx = std::max(-0.5, std::min(0.5, dx));
        double xr = t[0]->GetXaxis()->GetBinCenter(bxb) + dx*t[0]->GetXaxis()->GetBinWidth(bxb);
        double r = xr - (x - gPP);
        h.Fill(r); s2 += r*r; nf++;
    }
    rms = (nf > 0) ? std::sqrt(s2/nf) : 0;   // all residuals, no truncation
    FitStudent(h, sigma, nu);
}

struct Var { const char *label; double pp, rsh, a, halfFrac, gapEdge; };
struct Str { const char *label; int structure; double rstrip; };

} // namespace rob

void RunRobustness(const char *outDir = "robustness_out", int first = 0, int last = 100) {
    using namespace rob;
    gSystem->mkdir(outDir, kTRUE);
    RSDStripPanel *p = new RSDStripPanel();
    Var vars[] = {
        {"Base",   500, 1000, 30, 0.025,  0}, {"Rsh800", 500,  800, 30, 0.025,  0},
        {"Rsh1500",500, 1500, 30, 0.025,  0}, {"P300",   300, 1000, 30, 0.025,  0},
        {"P1000", 1000, 1000, 30, 0.025,  0}, {"A20",    500, 1000, 20, 0.025,  0},
        {"A50",    500, 1000, 50, 0.025,  0}, {"W40",    500, 1000, 30, 0.0125, 0},
        {"W10",    500, 1000, 30, 0.05,   0}, {"G15",    500, 1000, 30, 0.025, 15},
        {"G30",    500, 1000, 30, 0.025, 30} };
    Str strs[] = { {"trench", 1, 0}, {"no_structure", 0, 0},
                   {"RStrip500", 2, 500}, {"RStrip1000", 2, 1000}, {"RStrip2000", 2, 2000} };
    const double rins[2] = {0, 50};
    const int nVar = sizeof(vars)/sizeof(vars[0]);

    std::ofstream o(TString::Format("%s/Robustness_%d_%d.txt", outDir, first, std::min(last, nVar-1)).Data());
    o << "# variant structure Rin[Ohm] pitch[um] Rsheet[Ohm/sq] a[um] stripHalfFrac gapEdge[um] "
         "central[%] side[%] tmplSigma[um] tmplNu tmplRMS[um] Rside[Ohm] Rdiag[Ohm]\n";
    for (int iv = first; iv <= std::min(last, nVar-1); iv++) {
        const Var &v = vars[iv];
        bool stripOnly = (v.halfFrac != 0.025 || v.gapEdge > 0);
        gPP = v.pp; gA = v.a;
        for (const Str &s : strs) {
            if (stripOnly && s.structure != 2) continue;
            if (v.halfFrac != 0.025 && s.rstrip == 500) continue;   // 500 Ohm / 40 sq not integer
            p->SetStripHalfFrac(s.structure == 2 ? v.halfFrac : 0.025);
            p->SetPadRadius(v.a);
            double res[2][5];
            for (int ir = 0; ir < 2; ir++) {
                p->ConfigureForCheck(v.pp, s.structure, v.rsh, 50, rins[ir], s.rstrip);
                p->SetStripGapPad(v.gapEdge > 0 ? v.a + v.gapEdge : 0);
                std::vector<double> f;
                p->StaticHit(1.5*v.pp, 1.5*v.pp, f);       res[ir][0] = 100*(f[6]+f[7]+f[10]+f[11]);
                p->StaticHit(v.pp + 0.02*v.pp, 1.5*v.pp, f); res[ir][1] = 100*(f[6]+f[7]+f[10]+f[11]);
                TH2D *t[4]; BuildTemplates(p, t);
                TemplateReco(p, t, res[ir][2], res[ir][3], res[ir][4]);
                for (int q = 0; q < 4; q++) delete t[q];
            }
            p->DoResistanceMatrix();
            double rS = p->LastRside(), rD = p->LastRdiag();
            for (int ir = 0; ir < 2; ir++) {
                printf("ROB %-8s %-13s Rin=%3.0f central=%.2f side=%.2f tmpl sigma=%.2f nu=%.2f rms=%.2f Rside=%.1f Rdiag=%.1f\n",
                       v.label, s.label, rins[ir], res[ir][0], res[ir][1], res[ir][2], res[ir][3], res[ir][4], rS, rD);
                o << v.label << " " << s.label << " " << rins[ir] << " " << v.pp << " " << v.rsh << " " << v.a << " "
                  << (s.structure == 2 ? v.halfFrac : 0.025) << " " << v.gapEdge;
                for (int k = 0; k < 5; k++) o << " " << res[ir][k];
                o << " " << rS << " " << rD << "\n";
            }
            o.flush(); fflush(stdout);
        }
    }
    printf(">>> Done: results in %s/\n", outDir);
}
