PrependTo[$Path, ParentDirectory[DirectoryName[$InputFileName]]];
Get["Indep_m_dm/dlNdlxEW.m"];

masses = {10^4., 5*10^4., 10^5., 10^6., 10^7.}; 
canal = "b";

spectreAnnihilation[primaire_String, final_String, masseDM_?NumericQ, fichier_String, n_Integer : 200] :=
 Export[fichier,
  Prepend[
   Table[
    {10.^lx, 10.^dlNdlxIEW[primaire -> final][masseDM/1000, lx]/(10.^lx*Log[10.])},
    {lx, Subdivide[-5, -0.001, n]}],
   {"x", "dNdx"}],
  "CSV"];

Do[
 spectreAnnihilation[canal, "\[Gamma]", m, "resultats_masses/resultats_" <> ToString[Round[m]] <> "MeV.csv"],
 {m, masses}];

dNdlogx[c_, m_, x_?NumericQ] := 10^dlNdlxIEW[c -> "\[Gamma]"][m/1000, Log10[x]];

g = LogLogPlot[Evaluate[Table[dNdlogx[canal, m, x], {m, masses}]], {x, 10^-5, 1},
  Frame -> True, GridLines -> Automatic,
  FrameLabel -> {"x = E / m_DM", "dN / dlog10(x)"},
  PlotRange -> {All, {10^-2, 10^3}},
  PlotLegends -> (ToString[Round[#]] <> " MeV" & /@ masses),
  ImageSize -> 600];
Export["gamma_masses_loglog.png", g, ImageResolution -> 200];