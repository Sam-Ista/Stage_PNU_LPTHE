PrependTo[$Path, ParentDirectory[DirectoryName[$InputFileName]]];
Get["Indep_m_dm/dlNdlxEW.m"];

masses = 10.^Subdivide[4, 7, 49];
canaux = {"b", "W", "\[Mu]"};

nomsDossiers = <|"b" -> "b", "W" -> "W", "\[Mu]" -> "mu"|>;

If[!AllTrue[masses/1000., 5 <= # <= 10^5 &],
 Print["Masses hors de la plage de validité (5 GeV - 100 TeV)"]; Exit[1]];

(*Liste des masses (en MeV) pour Python*)
Export["masses.csv", Prepend[{Round[#]} & /@ masses, {"m_MeV"}], "CSV"];

spectreAnnihilation[primaire_String, final_String, masseDM_?NumericQ, fichier_String, n_Integer : 200] :=
 Export[fichier,
  Prepend[
   Table[
    {10.^lx, 10.^dlNdlxIEW[primaire -> final][masseDM/1000., lx]/(10.^lx*Log[10.])},
    {lx, Subdivide[-5, -0.001, n]}],
   {"x", "dNdx"}],
  "CSV"];

Do[
  dossier = FileNameJoin[{"resultats_masses", "canal_" <> nomsDossiers[c]}];
  If[!DirectoryQ[dossier], CreateDirectory[dossier]];

  cheminFichier = FileNameJoin[{dossier, "resultats_" <> ToString[Round[m]] <> "MeV.csv"}];
  spectreAnnihilation[c, "\[Gamma]", m, cheminFichier],
  {c, canaux}, {m, masses}
  ];

dNdlogx[c_, m_, x_?NumericQ] := 10^dlNdlxIEW[c -> "\[Gamma]"][m/1000., Log10[x]];

(*Un graphe par canal, avec 1 masse sur 7 pour rester lisible*)
masseTrace = masses[[;; ;; 7]];

Do[
  g = LogLogPlot[Evaluate[Table[dNdlogx[c, m, x], {m, masseTrace}]], {x, 10^-5, 1},
    Frame -> True, GridLines -> Automatic,
    FrameLabel -> {"x = E / m_DM", "dN / dlog10(x)"},
    PlotRange -> {All, {10^-2, 10^3}},
    PlotLegends -> (ToString[Round[#]] <> " MeV" & /@ masseTrace),
    ImageSize -> 600];
  Export["gamma_masses_" <> nomsDossiers[c] <> ".png", g, ImageResolution -> 200],
  {c, canaux}];
