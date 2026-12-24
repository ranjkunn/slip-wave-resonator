# Slip waves beneath a resonant surface

Scripts for the figures of the paper

> Manas Laddha and Kunnath Ranjith: Slip waves beneath a resonant surface. Manuscript prepared for *Zeitschrift für angewandte Mathematik und Physik* (2026).

The paper treats slip waves at the frictionless interface between an elastic layer and an elastic half-space, with mass-spring resonators on the free surface of the layer.

| Script | Case | Figures | Files written |
|---|---|---|---|
| `antiplane_slip.m` | anti-plane | 2 and 3 | `antiplane_dispersion`, `antiplane_gap_edge` |
| `inplane_slip.m` | in-plane | 4 and 5 | `inplane_dispersion`, `inplane_gap` |

Each figure is written as `.png` and `.eps` in the current folder.

## How to run

In MATLAB or GNU Octave, from this folder:

```matlab
antiplane_slip
inplane_slip
```

No toolboxes are needed. The parameters are in a block at the top of each script. With the values given, `inplane_slip` prints a critical thickness `wr*h/cs` of 2.421. The scripts have been run in GNU Octave 8.4.

## Use of AI

The dispersion relations were derived by the authors. The gap conditions and these scripts were produced with a large language model, Claude (Anthropic), as stated in the paper.

## Licence and citation

To be added by the authors: a licence, the DOI of the paper, and the DOI of the archived copy on Zenodo.
