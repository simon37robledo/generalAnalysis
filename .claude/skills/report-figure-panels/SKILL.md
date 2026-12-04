---
name: report-figure-panels
description: Rules for drawing, splitting and placing figure panels for the lizard aDVR paper, committee report and talks (MATLAB panels, report drivers in paperFigures\report). Use before creating, redrawing, resizing, splitting or laying out any figure panel, and before reviewing one.
---

# Figure panel rules (user, 2026-12-02/03)

These come from the user's reviews of committee report v4 and v6. They apply to every figure in the document:
main figures, supplementary figures and every later version.

## Size and proportion (most important)
- **Never change a panel's dimensions or proportions after it is drawn.** Draw each panel at the figure size its
  plotting function or paper script gives, and export it as is.
  - v6 stretched rasters from aspect 1.2 to 2.4-2.8 by resizing the figure to a layout slot, and the user rejected that.
  - Paper panels are printed at 300 dpi with `PaperPositionMode auto` (`VStimAnalysis.printFig`), so a paper panel's
    size = jpg pixels / 300 inch. A report panel must match that size (within 2 %) unless it is a new panel.
- **White space is fine.** Never fill a row by scaling or stretching a panel.
- In Word, every panel is placed at the same fixed scale (k = 0.62 of its exported size since v7, `reportStyle.m`;
  `build_docx.py` `rep:` panels). A row that does not fit is a layout error: move the panel to its own row, never shrink it.
- Fonts come from `figStyle` (never hard-coded). With the fixed scale, they print at the same size in every panel.
- **Proportional resizing is allowed** (user 2026-12-03): a panel may be enlarged or shrunk with width and height
  scaled alike (md: `B = rep:fig2_B scale=2.0`). Use it when a panel is too small to read (RF maps) or to keep a figure
  on one page. Never change one dimension alone.

## One letter per panel
- A figure with two or more axes groups (MB and SB rasters side by side, a swarm plus its paired difference, four
  region swarms) is **several panels**. Export each sub-axes group as its own PNG at its original sub-size, and give
  each its own letter.
- Split ONLY with `reportSplitFigure`. It renders the figure once, cuts the PNG between the axes groups, and checks
  that the parts re-joined equal the render. **Never split with `copyobj`**: in v7 the copies lost the drawing order
  and dropped the swarm mean bars.
- No fraction-difference panels: show the per-recording fraction comparison alone (user 2026-12-03).
- A figure fits on one page whenever possible. Do not push one panel alone onto the next page; scale panels
  proportionally instead.

## Content
- No titles or text above rasters (recording, unit, animal, trial counts). No footers under panels.
- Keep only axis labels, ticks, short legends and short relevant annotations (p-values are fine).
- Stimulus **icons** instead of abbreviations (MB, SB, MG, SG, MBR; `figStyle().stimIcons`, `stimIconTicks`,
  `iconGroupTicks`). Write words where no icon exists; never "MB-SB".
- Icon legends follow the order the stimuli appear in the trial: **static before moving** (static grating left of
  drifting grating).
- **"Slice an axis"** means a broken axis: keep the original scale, then jump over the empty range with break marks,
  so a flat curve still looks flat. It never means zooming the axis limits, which exaggerates small differences.
- Related panels use the same axis definition and limits (e.g. DSI and OSI both "relative to own shuffle threshold").
- Keep the **fraction-responsive comparison** (per-recording fraction + paired difference) next to the z-score and
  Δ firing rate panels wherever a stimulus comparison is shown (user: Figs 2 and 3 of the report).
- PSTHs: bins drawn as steps between edges. x axis "Time from onset (ms)" (no extra words such as "MG onset movement").
- Atlas images: dorsal (cortex) up; regions labelled with abbreviations (aDVR, Str, Cla, DMC, ADC, BF, PDC, Unl.),
  each defined in the legend.
- Animal colours from `animalColours`; one diverging z scale [-1, 3] for rasters.

## Checks before handing a panel over
1. Every printed number equals its CSV or struct (assert it in the driver). Quote panel values only.
2. **Open every PNG** and look for:
   - stretched proportions;
   - text above rasters;
   - abbreviations;
   - clipped labels;
   - legends overlapping data.
3. Compare the aspect ratio with the paper jpg (or its sub-axes share): fail above 2 % deviation.
4. Rasters drawn via `matlab -batch` come out blank: check that the dark-pixel fraction is above 0.

## Where things are
- Drivers: `visualStimulationAnalysis\paperFigures\report\ReportFigN.m`.
- Helpers in the same folder: `reportStyle.m`, `reportSavePanel.m`, `reportCapture.m`.
- Output: `W:\Large_scale_mapping_NP\Paper_figs\Committee_report\_build\panels_vN\`. Never write over the paper panels in `Paper_figs\`.
- Agent brief: `...\Committee_report\_build\AGENT_BRIEF_common.md` (this skill overrides its older slot-size section).
- The build pipeline is in the `committee-report-build` skill.
