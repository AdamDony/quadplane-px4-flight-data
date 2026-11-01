# Code and results for the IFAC J. Systems and Control revision

This folder holds the code and results of the revised manuscript

> M.N.-A.-A. Dony, M.A. Islam, *Transition control of a quadplane VTOL on a flight-identified model: a polytopic
> Lyapunov certificate and a barrier filter on measured lift*, IFAC Journal of Systems and Control (manuscript
> IFACSC-D-26-00899, revision 1).

The repository tag `ifacsc-revision-1` marks the version used in the paper. The scripts regenerate every number and
figure of the paper from the flight data in this repository.

## Contents

| Path | What it holds |
|---|---|
| `../data/telemetry/` | the 13 topic CSV files of the identified flight (4 September 2022) |
| `../data/archive/sessNNN/log001.px4log` | raw PX4 logs of the 15 sessions with transitions; `sess006` is the identified flight |
| `code_v5/ident/` | identification and interval rule (Section 3, Appendix A), archive parser and analysis |
| `code_v5/` | Algorithm 1 (`synth_v5.py`), filter rows (`filt_v5.py`), simulator and Algorithm 2 (`sim_v5.py`), final evaluation (`final_eval.py`), figures |
| `results/v5/` | every number of the paper: `ident_v5.*` (Table 3), `synth_v5.*` (Sections 5 to 7, Table 4), `final_eval.*` (Section 9), `scal_v5.json` (Section 10.2), `qp_timing_v5.json` (Section 8) |
| `results/v3`, `results/v4`, `results/design`, `results/*.json` | earlier stages that some scripts read (stored fits, comparison columns) |
| `figures/v5/` | the Results figures and the validation figure |
| `requirements.txt` | pinned Python environment (Python 3.10.6) |

All paths are relative to this repository (`code_v5/_paths.py`).

## How to run

```
python3.10 -m venv .venv && . .venv/bin/activate && pip install -r requirements.txt
cd code_v5/ident && python ident_v5.py                          # model class, Table 3
cd .. && for s in trim "lmi0 1" "lmibis 1" volume verify region feas cor2 cg prop4 post report; do python synth_v5.py $s; done
for s in corners near feas archive mc figs report; do python final_eval.py $s; done   # Section 9 (the Monte Carlo takes about 50 min)
python fig_validation_v5.py                                     # validation figure
python scal_v5.py check && python scal_v5.py alg1 && python scal_v5.py report   # timings of Section 10.2
```

Each stage writes its result into `results/v5/`. The Monte Carlo uses up to six processes and the seed 20261102.

## Licence

CC BY 4.0, as the rest of the repository.
