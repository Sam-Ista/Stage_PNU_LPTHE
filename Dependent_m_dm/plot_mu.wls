PrependTo[$Path, ParentDirectory[DirectoryName[$InputFileName]]];
Get["Indep_m_dm/dlNdlxEW.m"];

mDM = 1000.; (*GeV*)

spec[canal_, x_?NumericQ] := 10^dlNdlxIEW[canal -> "\[Gamma]"][mDM, Log10[x]];
dNdlogx[x_?NumericQ] := 10^dlNdlxIEW["\[Mu]" -> "\[Gamma]"][mDM, Log10[x]];

g = LogLogPlot[{spec["\[Mu]", x], spec["W", x], spec["\[Tau]", x],spec["e", x]}, 
  {x, 10^-5, 1},
  Frame -> True, GridLines -> Automatic,
  FrameLabel -> {"x = E / m_DM", "dN / dlog10(x)"},
  PlotRange -> {All, {10^-2, 10^3}},
  PlotLegends -> {"Mu+ Mu-", "W+ W-", "\[Tau]+ \[Tau]-", "e+ e-"},
  ImageSize -> 600];
Export["gamma_multi_loglog_1_TeV_mu.png", g, ImageResolution -> 200];

spectreAnnihilation[primaire_String, final_String, masseDM_?NumericQ, fichier_String, n_Integer : 200] :=
 Export[fichier,
  Prepend[
   Table[
    {10.^lx, 10.^dlNdlxIEW[primaire -> final][masseDM, lx]/(10.^lx*Log[10.])},
    {lx, Subdivide[-5, -0.001, n]}],
   {"x", "dNdx"}],
  "CSV"];

spectreAnnihilation["\[Mu]", "\[Gamma]", 1000., "resultats_1_TeV_Mu.csv"];