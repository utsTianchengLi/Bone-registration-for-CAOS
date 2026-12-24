---
venue: ICRA
year: 2025
repo: utsTianchengLi__Bone-registration-for-CAOS
url: https://github.com/utsTianchengLi/Bone-registration-for-CAOS
commit: 6356ef8
paper: Partial-to-Full Registration based on Gradient-SDF for Computer-Assisted Orthopedic Surgery
languages: MATLAB
ros: none
upstream_docker: none
replication_files: Dockerfile, .dockerignore, docker/run_demo.sh, docker/demo.m, docker/sensitivity.m, docker/shims/{griddedInterpolant,eul2rotm,rotm2eul,importdata,alpha}.m
base_image: ubuntu:24.04 (GNU Octave 8.4)
gpu_required: "no"
data: bundled (one recording of 914 probe points on a hip sawbone, 3 start landmarks, 10 targets, mesh, gradient-SDF)
demo: the authors' main_registration_realdata.m, unmodified, in GNU Octave, then a comparison with the paper's Table V (electromagnetic tracking, hip)
run_command: docker build -t osrr/utstianchengli__bone-registration-for-caos:demo . && docker run --rm osrr/utstianchengli__bone-registration-for-caos:demo
result: partial
result_detail: "bundled hip recording: mean target registration error 2.18 mm, distance to mesh 0.665 mm, consistent with the paper's mean over four hip models (Table V, EM hip: 2.719 and 0.662 mm); the other experiments (femur, optical, simulated data, baselines) are not in the repository"
fixes: Octave shims for griddedInterpolant, eul2rotm, rotm2eul, importdata and alpha; Xvfb and a font package for the figures
image_size: 1 GB
build_minutes: 1
work_minutes: 46
date: "2026-12-24"
---

## Summary

The repository registers points, taken with a tracked probe on part of a hip bone model, to the full bone model. It
uses a voxel grid of signed distances and gradients (gradient-SDF) and a Cauchy M-estimator that removes outliers.
The authors' script runs unmodified in GNU Octave with five small shims. On the bundled recording the mean target
registration error (TRE) is **2.18 mm** and the distance to the mesh **0.665 mm**. The paper gives 2.719 mm and
0.662 mm for electromagnetic (EM) tracking on hips. The criterion, fixed before the first run, passes.

The result is `partial` because the repository releases one recording only. The paper's table row sums up four hip
models, and the other experiments (femur, optical tracking, simulated noise and outliers, baselines) have no code or
data here.

## Repository

- `main_registration_realdata.m` is the only entry point. `Gsdf_hip.mat` and `mesh_hip.mat` hold the bone model,
  `hip1.csv` and `real_hip_fea.csv` the tracker data. The README has only a title; there is no licence file.
- **Paper.** Li, Walker, Hammoud, Zhao, Huang, "Partial-to-Full Registration based on Gradient-SDF for
  Computer-Assisted Orthopedic Surgery", ICRA 2025, DOI 10.1109/ICRA55743.2025.11127578, arXiv 2410.03078. The README
  does not name it, but the paper links this repository on its first page.
- **Which experiment.** The CSV rows are 25 ms apart (40 Hz), which is the paper's rate for the EM tracker (optical:
  80 Hz), so the data belongs to the row "Electromagnetic, Hip" of Table V. This is our reading; the repository does
  not say it. The paper mentions 600 points for the pelvis, the file has 914.
- An earlier script for a simulated tibia is in the git history; the authors removed it, and we do not use it here.

## Steps

1. Criterion, written before the first run: the unmodified script ends, TRE <= 3.40 mm and distance <= 0.83 mm (the
   paper's EM hip values + 25 %), and TRE better than at the 3-landmark start.
2. Functions missing in Octave 8.4 were added in `docker/shims/` (ours, not the authors'):
   - `griddedInterpolant`: linear and nearest on a regular 3-D grid, with extrapolation as in MATLAB;
   - `eul2rotm`, `rotm2eul`: ZYX order;
   - `importdata`: returns the numeric columns to the right of the text columns, as we understand MATLAB does, so that
     the script's `.data(:,4:6)` is Tx, Ty, Tz;
   - `alpha`: does nothing (transparency of the figures only).
3. First run: `error: __go_axes__: ft_text_renderer: invalid bounding box, cannot render`. The image had no font that
   Octave could use; `fonts-freefont-otf` fixed it.
4. Second run: PASS. All later runs gave the same numbers.
5. Independent check outside Docker: a short Python/SciPy version of the method (own interpolation, SVD for the
   landmark fit) gives TRE 2.1835 mm with 911 points kept, the same as Octave. See also the reviewer note.
6. Start-pose test (`docker/sensitivity.m`). The authors' point-by-point loop takes 14 to 17 s per registration in
   Octave and minutes when it does not converge. The sweep therefore uses a vectorised copy written by us, which is
   compared with the authors' loop on six poses.

## Result

```
[demo] whole script incl. loading and drawing: 22.9 s
[demo] points 914, kept 911, removed 3, outlier rounds 2, iterations in last round 5
[demo] TRE per target [mm]: 2.65 2.45 3.48 2.87 1.49 1.44 2.46 1.81 1.37 1.82
[demo] mean TRE: 3-landmark start 17.377 mm -> registered 2.183 mm (paper, EM hip: 2.719)
[demo] distance to mesh vertices: script's Error_sdf 0.665 mm (paper CD, EM hip: 0.662)
[demo]   same, points really kept 0.657 mm; all points 0.665 mm; all points at the start pose 3.114 mm
[demo] |SDF| of the kept points: mean 0.360 mm, max 2.973 mm
[demo] RESULT: PASS (TRE 2.183 <= 3.40 mm, distance 0.665 <= 0.83 mm, TRE better than the start)
```

| Bundled hip recording | Paper, Table V, EM, hip | This run |
| --- | --- | --- |
| Mean TRE over 10 targets | 2.719 mm (four hip models) | **2.183 mm** (one recording) |
| Distance to the model (CD) | 0.662 mm | **0.665 mm** |
| Mean TRE at the 3-landmark start | not given | 17.38 mm |

**Run time.** The paper says less than 1 s. The authors' loop needs 14 to 17 s in Octave (load 3 to 7 on 8 threads), which is slow with scalar
loops; MATLAB was not tested, so this says nothing about the
time in MATLAB. The vectorised copy needs about 0.05 s for the same result.

**Start pose.** Extra offsets were added to the authors' 3-landmark start, 50 random directions each:

| Extra offset | TRE <= 3.40 mm | Median TRE |
| --- | --- | --- |
| rotation 10 deg | 50 of 50 | 2.18 mm |
| rotation 20 deg | 42 of 50 | 2.18 mm |
| rotation 30 deg | 45 of 50 | 2.18 mm |
| rotation 45 deg | 34 of 50 | 2.18 mm |
| rotation 60 deg | 23 of 50 | 39.46 mm |
| rotation 90 deg | 0 of 50 | 70.29 mm |
| translation 10 mm | 34 of 50 | 2.18 mm |
| translation 20 mm | 12 of 50 | 31.50 mm |
| translation 40 mm | 2 of 50 | 48.39 mm |
| translation 80 mm | 2 of 50 | 76.93 mm |

The offsets are added to a start that already has an error (17.4 mm at the targets), so they are not the total error.
This is one recording, on a cup-shaped surface, with random directions, and the test is ours. The paper describes the
behaviour over its own experiments ("quite robust to inaccurate initial translation, but does require a reasonable
initial rotation") and gives no numbers, so this table neither confirms nor contradicts it. See also
the reviewer note.

Of the six poses compared, the copy and the authors' loop agree on five. In the sixth (20 mm) neither
converges within 100 iterations; both end at a wrong pose, and a change of 1e-10 mm in the start can also change it:

```
[sens] own 3-landmark start: TRE 2.183 mm, kept 911, estimator time 17.23 s
[sens] same start, vectorised copy: TRE 2.183 mm, kept 911, estimator time 0.048 s
[sens] largest difference to the authors' loop (R, t [mm]): 1.1e-14
[sens]   check, rotation [deg] 10: authors' loop TRE 2.1835, kept 911, 5 it.; copy TRE 2.1835, kept 911, 5 it.; copy from a start moved by 1e-10 mm TRE 2.1835
[sens]   check, translation [mm] 10: authors' loop TRE 43.3070, kept 529, 20 it.; copy TRE 43.3070, kept 529, 20 it.; copy from a start moved by 1e-10 mm TRE 43.3070
[sens]   check, translation [mm] 20: authors' loop TRE 64.2175, kept 592, 100 it.; copy TRE 63.6009, kept 577, 100 it.; copy from a start moved by 1e-10 mm TRE 63.0920
[sens]   check, translation [mm] 40: authors' loop TRE 56.8963, kept 197, 42 it.; copy TRE 56.8963, kept 197, 42 it.; copy from a start moved by 1e-10 mm TRE 56.8963
[sens]   check, translation [mm] 80: authors' loop TRE 76.0692, kept 175, 6 it.; copy TRE 76.0692, kept 175, 6 it.; copy from a start moved by 1e-10 mm TRE 76.0692
```

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/utsTianchengLi__Bone-registration-for-CAOS.git
cd utsTianchengLi__Bone-registration-for-CAOS
docker build -t osrr/utstianchengli__bone-registration-for-caos:demo .
docker run --rm osrr/utstianchengli__bone-registration-for-caos:demo
```

It takes about half a minute and needs no GPU. To keep the three figures and `result.csv`:

```
mkdir -p out
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/out:/out" -e OUT_DIR=/out osrr/utstianchengli__bone-registration-for-caos:demo
```

Start-pose test (5 to 7 minutes):

```
docker run --rm osrr/utstianchengli__bone-registration-for-caos:demo docker/run_demo.sh sensitivity
```

## Limitations / notes

- One recording is compared with a table value that sums up four hip models. A TRE below the paper's is
  therefore not an improvement over the paper.
- Tables II to IV (simulated noise and outliers), the femur and optical rows of Table V, and the baselines (ICP, CPD,
  JRMPC, Go-ICP) cannot be repeated from this repository. The code that builds the gradient-SDF is not included either.
- The script's `Error_sdf` is the mean distance (mm) from each registered point to the nearest mesh vertex. This fits the
  paper's definition of the CD, "the average distance between each point in one set to its nearest neighbor found in
  another". The opposite direction (whole mesh to the partial points) would be about 51 mm, so it cannot be meant.
- Small indexing slip in the script: `Error_sdf` and the result figure take `inlinear_id`, which counts within the
  reduced point set, as an index into all points. Three points are removed here, so the script measures the first 911
  points instead of the 911 kept. With the right points the distance is 0.657 mm instead of 0.665 mm. The TRE is not
  affected.
- `GZgrid_bound` is built from `FY` instead of `FZ`, but it is never used.

## Reviewer note (2026-12-24)

- A fresh clone was built and run again: the demo gives the same numbers (2.183 mm, 0.665 mm, 911 of 914 points kept).
  The start-pose table is also the same. The authors' loop took 9.4 s this time (Octave, less busy computer).
- A second Python/SciPy recomputation, written without the shims, gives a TRE of 2.1835 mm and a distance of 0.6650 mm.
  The CSV columns were chosen by their header names (Tx, Ty, Tz) and checked with the geometry: the distances between
  the 10 measured targets differ by 1.3 mm on average from those between the 10 CT targets, with a scale of 1.007. So
  the columns and the unit (mm) are right.
- A direct rigid fit to the 10 targets themselves gives 1.44 mm. This is about the lowest value possible with these
  measured targets, and the registration, which does not use them, comes to within 0.74 mm of it.
- Start pose: the same Python version, with other random directions, also reaches the result from 50 of 50 starts at
  10 degrees and 34 of 50 at 10 mm. The starts further away depend on the width of the kernel. An earlier script of the
  authors, in the git history, had `alpha = 0.001`, which is almost plain least squares. With a first pass at this value
  and then the released `alpha = 1`, 50 of 50 starts succeed at 10 mm (34 without), 46 of 50 at 20 mm (13 without) and 48 of 50
  at 30 degrees (36 without). This fits the paper's remark on the initial translation. It was tested in Python only.
