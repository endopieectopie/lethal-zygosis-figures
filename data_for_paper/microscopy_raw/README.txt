Raw confocal microscopy frames matching the figure panels.
Copied (unmodified) from the acquisition archive on E:\THIS ONE TAT.

Only the SubVolumes (fields of view) actually used in figures are kept.
Per-SubVolume acquisition metadata (xml properties, channel LUTs) is in
each MetaData/ folder. The book does not read these files at render --
they are raw-data provenance for the baked assets.

figS1_EcoRVRight/   figS1 competition microscopy (lab EcoRV +/- RP4)
  T3/RGO, T5/RGO    channel splits (ch00/ch01), SubVolumes 002,003,005,006
                    per timepoint = the 4 condition columns x 2 rows.
                    These are the same frames embedded as image2-9.tif in
                    figs_assembly/FigS2.pptx and read by figures/figS1.qmd.

fig4C_WT/           fig4C natural-isolate competition timecourse
                    (= "K9-K10 day1 t4" acquisition; files prefixed t4+)
  MGO, RGO          magenta-green / red-green channel splits, SV 008,009,012,013
  MGOver, RGOver    merged overlays, same SVs (SV013 exists only as RGOver)
                    assets/fig4c_frames*/SubVolume*.png are downscales of
                    the RGOver frames (verified by pixel match).

figS2_stain_lab/    figS2A PI-stain cells (lab EcoRV +/- RP4)
  T3/RGO, T5/RGO    channel splits, even SubVolumes 002,004,006,008
                    (= deleted dirs stain_t3_lab; s1/s2_cells were sliced
                    from composites rendered from these)

figS6_stain_Frances/ figS6 PI-stain cells (natural isolates R1.3/R1.9)
  T3/RGO            channel splits, odd SubVolumes 001,003,005,007
                    (= deleted dir stain_t3_Frances; frames also embedded
                    downscaled in figs_assembly/FigS6.pptx)

Notes
- Magenta-green (MGO) variants exist only for the WT acquisition; the
  EcoRV and stain experiments were exported red-green (RGO) only.
- microscopy_panel_sources.zip (sibling file) keeps the merged overlay
  versions of the figS1 + fig4C frames, matching the baked assets 1:1.
