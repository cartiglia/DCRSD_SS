// Export the sheet-resistance maps used by the network (referee item A1).
// For each node: R_eff = 1 / g_max, with g_max the largest conductance of its edges inside
// the domain (for a square of side h, g = 1/R_sheet; along a strip g = 1/R_sheet + 1/R_strip,sq,
// the strip conductance being applied to the edges along the strip direction).
// Trench nodes (cut from both sides) are flagged with -1.
// Structures: trench, resistive strip (total 1000 Ohm), no structure; p = 500 um,
// R_sheet = 1000 Ohm/sq, a = 30 um, R_in = 0.
// Output: <outDir>/sheetmap_<structure>.txt, lines "x_um y_um R_eff" (R_eff in Ohm/sq).
// Usage: root -l -q 'ExportSheetMaps.C("outDir")' < /dev/null   (GUI needed: no -b)
#include "DCRSD_SurfaceSimulator.c"

void ExportSheetMaps(const char *outDir = "sheetmaps") {
    gSystem->mkdir(outDir, kTRUE);
    RSDStripPanel *p = new RSDStripPanel();
    struct S { const char *label; int structure; double rstrip; };
    S ss[3] = { {"trench", 1, 0}, {"strip1000", 2, 1000}, {"no_structure", 0, 0} };
    const double PP = 500;
    const int nd = 100, n = 3*nd + 1;
    const double h = PP/nd;
    for (auto &s : ss) {
        p->ConfigureForCheck(PP, s.structure, 1000, 50, 0, s.rstrip);
        std::ofstream o(TString::Format("%s/sheetmap_%s.txt", outDir, s.label).Data());
        const int di[4] = {1, -1, 0, 0}, dj[4] = {0, 0, 1, -1};
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            double r;
            if (p->IsTrenchNode(i, j)) r = -1;
            else {
                double gmax = 0;
                for (int k = 0; k < 4; k++) {
                    int ni = i + di[k], nj = j + dj[k];
                    if (ni < 0 || nj < 0 || ni >= n || nj >= n) continue;
                    // edge (i,j)->(ni,nj): GetEdgeConductance expects the lower node and +1 steps
                    int ii = std::min(i, ni), jj = std::min(j, nj);
                    gmax = std::max(gmax, p->GetEdgeConductance(ii, jj, std::abs(di[k]), std::abs(dj[k])));
                }
                r = (gmax > 0) ? 1.0/gmax : -1;
            }
            o << i*h << " " << j*h << " " << r << "\n";
        }
        printf("MAP %s written\n", s.label);
    }
}
