# Quantization by attractors of a self-written field in a two-body Coulomb atom with spin

*Draft (English translation of `Artykul-prototyp.md`, audit 1349; draft audit 1332; figures audits 1333 and 1335, `figures/prototyp/`; methods audit 1334, Section 2.1). All numbers come from audits of the CREM-QI project; numbers in brackets [NNN] refer to
`audits/2026-09-10-para-ortho-after-dipole-fix.txt` and `audits/data/section-NNN/`. The prototype program is offline
(`audits/data/section-878/local878.cpp` for basins and capture, and `audits/data/section-NNN/local9xx.cpp`–`local13xx.cpp`); the model engine (`Model.md`, `Artykul.md`) is not used here.*

---

## Abstract

We study a classical model of the hydrogen atom and of positronium in which the relative orbit of two bodies writes its action phase
into a field with finite memory, and this field guides the orbit. The dynamics is relativistic, with retardation, with the magnetic
moments and BMT precession of both particles. The levels $J=n$ are **attractors** of this system: an orbit started between
levels drifts towards the nearest one, holds the lock to $J-n\le2.4\cdot10^{-5}$, and its energy equals the
Bohr energy at the given $J$ to $4.6\cdot10^{-6}$, independently of the angular momentum. The same dynamics yields
Sommerfeld relativity with recoil, the exact two-body Darwin term, BMT precession, the frequency and energy balance of the
$2\to1$ transition, and the $n=1$ lock survives a photon jump in the field left by the $2P$ state without any latch.
The quantization scale does not follow from the dynamics: the target $2\pi n$, the Maslov half and the contact coefficients are put in by hand. Compared with
known pilot-wave work — walking droplets on a vibrated bath, which have a self-written field with orbits
quantized only in two-dimensional settings, and a relativistic analogue of the Bohr atom with an imposed field — the combination of
self-written-field attractors with a two-body Coulomb atom, spin, retardation and comparison with measurements is new.

---

## 1. Introduction

A droplet bouncing on a vibrated bath is guided by the wave it leaves behind, and in an external force field it settles on
orbits with quantized radius and angular momentum: in a rotating frame [Fort et al. 2010], in a harmonic
potential [Perrard et al. 2014], and in a stroboscopic model it forms a set of many coexisting attractors
[López, Valani 2024]. Closest to an atom is a numerical droplet in a two-dimensional $1/r$ force from a charged line
[Tambasco et al. 2016]: circular orbits are quantized and become chaotic through period doubling, but without Bohr
levels. On the other side, a relativistic analogue of the Bohr atom in a three-dimensional Coulomb field [Jamet, Drezet 2021]
reproduces the Bohr–Sommerfeld formula, but there the field is decoupled from the source and quantization follows from continuity of the wave —
stability and transitions were left open. A literature review [1331] found no work that combines both elements.

We show that in a two-body Coulomb atom the field written by the orbit itself produces the levels as attractors of the dynamics, and
we measure how far this dynamics reaches quantitatively: to relativity, recoil, spin, transitions and the photon jump.
Equally important is what it does not give — the quantization scale — and we say so explicitly.

---

## 2. Model

**Dynamics.** Two point particles with masses $m_1$, $m_2$ and opposite charges interact through retarded
Liénard–Wiechert fields; each carries a magnetic moment whose size follows from the measured $g$, and a spin precessing according to BMT. Continuous
radiation is compensated explicitly (switch SRET), so the orbit does not collapse [1116, 1255].

**Memory field.** The relative motion writes two complex fields in the configuration space $\mathbf r=\mathbf x_2-\mathbf x_1$:
$\psi$ with the action phase $\oint\mathbf p\cdot d\mathbf x$ and $\chi$ with the phase of the radial clock. The source has
width $W=a_0/(2\mu)$, and the memory has damping $\Gamma=1/(2\tau)$ [1156, 1157]. The field lives in configuration space,
not in physical space: fields in physical space carrying the phase of each particle separately share the action in the proportion $m_j/M$ and
give hydrogen with $J=n\cdot1.000544617$ and positronium without an $n=1$ state, contrary to measurements [1170].

**Guidance.** The orbit feels the potential $V=U_0\cos(\arg\psi-\varphi)$, where $\varphi$ is the phase of the particle clock
(form P, track 1116). The force does not depend on the field amplitude, only on its phase. The hydrogen $2P$ line does not depend on $U_0$ in the window
$[10^{-8};10^{-6}]$ Ha [1158, 1163]; Ps levels were checked at $U_0$ from $2\cdot10^{-6}$ to $8\cdot10^{-6}$ Ha (Section 2.1).

### 2.1. Numerical methods

**Units and integration.** Atomic units ($\hbar=e^2=1$, masses in $m_e$), speed of light $C=137$ a.u. (switch
`C`; in the first core tests $C=10$). The motion of both particles and the clock phases are integrated with a 4th-order Runge–Kutta method with a
fixed step `H` (0.005 a.u. in line A, 0.0025 a.u. in the form-P runs). The motion is planar, in the centre-of-mass frame;
the fields $\psi$, $\chi$ live on a square grid with spacing `DX` in the space $\mathbf r=\mathbf x_2-\mathbf x_1$. Each deposit
has a Gaussian kernel of width `W`, reaches the field with a delay `TAUEX` and decays with damping `GAM`. One row
of program output is one cycle of the orbit (pericentre or full revolution).

**Two lines of programs.** All results come from offline programs `audits/data/section-NNN/localNNN.cpp`; each
next one is the previous one plus one switch which, at its default value, gives output byte-identical to the
predecessor (checked before every run).

- *Line A* (`local871.cpp` → `local878.cpp`, audits 871–888): `MODE 0` — non-relativistic Coulomb without retardation;
  guidance by the force $\mathbf F=\kappa\nabla\,\mathrm{Re}[\psi(\mathbf r)e^{-i\varphi_s}]$, which depends on the field amplitude;
  clock `CLOCK 3`, $d\varphi/dt=\sum_i\mathbf p_i\cdot\mathbf v_i$, with spin the phase minus $\sum_i m_{s,i}\Omega_{z,i}$ (spin projections $m_{s,i}$)
  (Thomas–BMT). Basins and capture come from this line (Figs. 1, 2): `W=2.0`, `DX=0.4000` (hydrogen), `W=4.0`, `DX=0.8000` (Ps),
  `H=0.005`, `C=137`.
- *Line B, form P (track 1116)*: `local1104.cpp` with `FORM 1` — the potential $V=U_0\cos(\arg\psi-\varphi)$ and the same for $\chi$
  with the radial phase ($U_0=-\kappa$), a force independent of the amplitude — followed by `local1107.cpp` (`BETA`, in use `BETA=0`),
  `local1159.cpp` (`WAUTO 1`: $W=a_0/(2\mu)$, $DX=W/5$), `local1214.cpp` (`SSD`, the partner's dipole field in BMT),
  `local1215.cpp` (`ANN`, phase of virtual annihilation, Ps only), `local1325.cpp` (`DUMPF` / `LOADF`, a jump that keeps
  the fields and phases); branch `local1244.cpp` (`RCAN`, canonical Darwin momentum in the $\chi$ clock). Base program `MODE 1`:
  Liénard–Wiechert fields of the partner at the retarded time (`XRET 1`), Landau–Lifshitz reaction (`LL 1`) and its explicit return
  averaged over the orbit (`SRET 1`, `SAVG 1`); the $\chi$ clock is the radial action (`RCLK 1`) with a jump of $-\pi/2$ at every
  turning point (`MAS 1`). Basins and capture on track 1116 also come from this line (Figs. 1b, 2b): run settings of 1325,
  circular orbits, `TEND=50000` (starts 0.80–1.60) and `TEND=300000` (start 0.95).

Parameters of the form-P runs in audit 1325: hydrogen `GAM=7.559e-9` ($=1/(2\tau_{2p})$), `KAPPA=-2e-07` ($U_0=2\cdot10^{-7}$ Ha);
Ps `GAM=3.781558e-09`, `KAPPA=-4e-06` ($U_0=4\cdot10^{-6}$ Ha, inside the window checked for Ps, see below);
`H=0.0025`; channels via `MS1`, `MS2` (hydrogen $F=0$: $-\tfrac12,+\tfrac12$; $F=1$: $+\tfrac12,+\tfrac12$; for Ps p-Ps
and o-Ps likewise).

**Independence of $U_0$.** The window was checked separately for each quantity, by comparing runs that differ only in $U_0$:

- the hydrogen $2P$ line ($F=0$ and $F=1$): $U_0=10^{-8}$, $10^{-7}$, $2\cdot10^{-7}$ and $10^{-6}$ Ha, the line residual changes
  by at most 0.0062 MHz $=2.6\cdot10^{-5}$ µeV (0.0002 MHz at $10^{-8}$ Ha); without guidance ($U_0=0$) by 0.0318 MHz
  $=1.3\cdot10^{-4}$ µeV, against a window scatter of 0.1965 MHz [1158, 1163];
- the $S$ level $(n,L)=(2,\tfrac12)$ without spin: $U_0=2\cdot10^{-6}$ and $4\cdot10^{-6}$ Ha, $Q=D/T$ 1.00005 and 1.00006 (hydrogen),
  1.00008 and 1.00010 (Ps); doubling $U_0$ shifts the level by $-0.346$ MHz $=-1.43\cdot10^{-3}$ µeV (hydrogen) and
  $-0.365$ MHz $=-1.51\cdot10^{-3}$ µeV (Ps) [1204];
- the Ps $P$ level $(2,\tfrac32)$ without spin, the same $U_0$: $-0.033$ and $-0.109$ MHz from the target, change $-0.076$ MHz
  $=-3.1\cdot10^{-4}$ µeV [1205];
- the Ps 1S level without spin: $4\cdot10^{-6}$ and $8\cdot10^{-6}$ Ha, $-6.988$ and $-6.825$ MHz from the target, change $+0.163$ MHz
  $=+6.7\cdot10^{-4}$ µeV [1207];
- the spin part of $2^3P$ o-Ps ($M_S=+1$): $2\cdot10^{-6}$ and $4\cdot10^{-6}$ Ha, $+3655.151$ and $+3655.221$ MHz, change
  $+0.070$ MHz $=+2.9\cdot10^{-4}$ µeV [1214];
- contact and annihilation in 1S o-Ps: $4\cdot10^{-6}$ and $8\cdot10^{-6}$ Ha, ratio $1+5.8\cdot10^{-7}$ [1217];
- contact in 1S p-Ps: the same $U_0$, $-87\,811.053$ and $-87\,811.070$ MHz (ratio $1+1.9\cdot10^{-7}$); the 1S hyperfine splitting
  changes by $+0.094$ MHz $=+3.9\cdot10^{-4}$ µeV [1337].

Ps is therefore checked in the window $[2\cdot10^{-6};8\cdot10^{-6}]$ Ha, which contains its runs 1325 and 1335 ($4\cdot10^{-6}$ Ha);
the hydrogen and Ps windows overlap only for the $S$ level without spin [1204]. For p-Ps the 1S contact was checked [1337];
the spin part of $2^1P$ p-Ps was not computed at two values of $U_0$, and there are no Ps levels below $2\cdot10^{-6}$ Ha. The level shifts on
doubling $U_0$ (up to 0.37 MHz) are small compared with the Ps lines, but larger than the readout error of the hydrogen $2P$ line.

**Readouts.** The cycle action $J$ is $\frac1{2\pi}\oint\mathbf p\cdot d\mathbf x$ with a correction for the centre-of-mass motion
$J_{orb}=J_{tot}+L_{cm}\,p$ (since audit 1112; $p$ — pericentre rotation per cycle); in line A the orbital action is
$J_\varphi=J_{tot}-(m_{s,1}\Phi_1+m_{s,2}\Phi_2)/2\pi$ (spin phases $\Phi_i$). The energy level is the time average of the energy over a cycle,
`EJs` (with $\gamma-1$ computed without cancellation of digits, switch `CMD 1`). Lines are differences of levels from time windows, with
a readout error of 0.01–0.02 MHz for the hydrogen $2P$ [1114]. The drift rate in Fig. 1 is a linear fit of $J_\varphi(t)$ from
$t=5\cdot10^3$ a.u.

**Assignment of results to programs.** “Offline” means analysis of stored output without a new run.

| section | result | audits | program |
|---|---|---|---|
| 2 | independence of $U_0$ | 1158; 1163, 1204, 1205, 1207; 1214; 1217, 1337 | `local1107.cpp`; `local1159.cpp`; `local1214.cpp`; `local1215.cpp` |
| 3.1 | lock $J=n$ in all channels | 949; 1055; 1056 | `local947.cpp`; offline (archives 871–891); `local878.cpp` |
| 3.1 | basins, $J_b$, capture (Figs. 1, 2) | 1273, 1275; 1274 | `local878.cpp`; offline (ring model) |
| 3.1 | basins and capture on track 1116 (Figs. 1b, 2b) | 1335 | `local1325.cpp` |
| 3.1 | capture time $\propto1/U_0$; rate curve | 1337, 1338; 1339 | `local1325.cpp`; offline |
| 3.1 | boundary $J_b=n+\tfrac12$ at $n=2/3$ and another $U_0$ | 1340 | `local1325.cpp` |
| 3.1 | phase lag $D$ at the level and at the boundary | 1341 | offline (PHD columns of `local1325.cpp`) |
| 3.1 | $D$ as a sum of traces; capture map | 1342 | offline (PHD columns of `local1325.cpp`) |
| 3.1 | $dJ/dt=U_0J\sin D$ from the form of the force | 1343 | offline (`local1325.cpp`, lines 275–277, 319–320) |
| 3.1 | capture in a field loaded from a $J=1$ orbit | 1344 | `local1325.cpp` |
| 3.1 | capture delay versus field length $N$ | 1345 | `local1325.cpp` |
| 3.1 | gradient deviation and the spread of $D$ within a cycle | 1346 | offline (PHD columns of `local1325.cpp`) |
| 3.1 | gradient deviation and the grid ($DX=W/7.5$, $W/10$) | 1347 | `local1325.cpp` |
| 3.1 | gradient deviation and radial motion | 1348 | offline (columns `rmin`, `rmax`, PHD of `local1325.cpp`) |
| 3.1 | lower bound of the capture time | 1351 | offline (archives of `local1325.cpp`) |
| 3.1 | factor $R$ versus the start $J_0$ | 1352 | `local1325.cpp` |
| 3.1 | muonium: $\chi$ coherence with and without spinor phase | 1355 | `local1325.cpp` |
| 3.1 | true muonium: $\chi$ coherence and $R$ | 1356 | `local1325.cpp` |
| 3.1 | capture onto the Langer 1S torus | 1357 | `local1325.cpp` |
| 3.1 | $\chi$ coherence by the phase per revolution | 1358 | offline (archives of `local1325.cpp`) |
| 3.1 | mass scaling and spin in the equations | 1353 | offline (`local1325.cpp`, lines 182, 247, 260–269, 336–346, 377–382) |
| 3.1 | $\chi$ coherence and spinor phase in Ps | 1354 | offline (archives of `local1325.cpp`) |
| 3.1 | contact density on the 1S torus | 1360; 1184 | offline (columns `rmin`, `rmax` of archives of `local1325.cpp`); offline (`ana1184.py`) |
| 3.1 | choice of the 1S torus from intermediate starts | 1361 | `local1325.cpp` |
| 3.1 | long Ps runs: lock on the Langer ellipse | 1369 | `local1325.cpp` |
| 3.1 | long Ps run from the start 0.9: drift towards the circle | 1377 | `local1325.cpp` |
| 3.1 | basin boundary between the Langer ellipse and the circle for Ps (starts 0.78–0.87) | 1382 | `local1325.cpp` |
| 3.1 | Ps landing in 1S: fraction above the saddle against the lifetime measurement | 1391 | offline (numbers from 1377, 1382, landing rule from `crem_interactions.cpp`) |
| 3.1 | statistics of the family $J=1$ | 1370 | offline (archives of `local1325.cpp`) |
| 3.1 | ensemble $L\,dL$: positions, moments, contact, decay shape | 1392 | offline (analytic Kepler orbits) |
| 3.1 | 1S torus in an electric field: polarizability | 1394 | offline (secular model with Sommerfeld precession) |
| 3.1 | prototype in an electric field: induced dipole | 1395 | `local1395.cpp` |
| 3.1 | 1S torus in an electric field: full 3D motion, plane tilting | 1396 | `p1396.cpp` (one body, 3D orbit) |
| 3.1 | 1S polarizability from rules Q + B (Born correspondence) | 1406 | offline (`p1406.py`) |
| 3.1 | quenching of 2S by an electric field: rule Q against the rigid periapsis | 1408 | offline (`p1408.py`) |
| 3.1 | 2S torus in an electric field: Stark against Sommerfeld precession, photon threshold | 1410 | offline (`p1410.py`) |
| 3.1 | persistence of the Ps circle up to $5.2\cdot10^6$ a.u. (beyond $\tau$ of p-Ps) | 1400 | `local1325.cpp` |
| 3.1 | $E=$ Bohr($J$); dark state | 954; 876, 877 | `local952.cpp`; `local876.cpp`, `local877.cpp` |
| 3.1 | darkness in the base program: Larmor power and its return | 1402 | offline (R runs of `local1325.cpp`) |
| 3.1 | the source $\lvert\psi\rvert^2$ instead of the return in the base program | 1403 | `local1325.cpp` |
| 3.1 | self-reaction into the field account instead of the return | 1404 | `local1404.cpp` |
| 3.1 | guidance strength and the field account in hydrogen 1S | 1405 | `local1404.cpp` |
| 3.1 | "downward-only" drag and the decay of 2P | 1407 | offline (`p1407.py`) |
| 3.1 | $L$ and $J_r$ as attractors | 1017; 953; 1018 | `local1017.cpp`; `local952.cpp`; `lock744.cpp` |
| 3.2 | Sommerfeld, apsidal precession | 906–945 | `local904.cpp`, `local923.cpp` |
| 3.2 | recoil = two-body Darwin | 1169; 1263 | `local1159.cpp`; `local1244.cpp` |
| 3.2 | BMT spin precession | 904; 959–961 | `local904.cpp`; `local952.cpp`, `local961.cpp` |
| 3.3 | hydrogen $2P$ line | 1163; 1173 | `local1159.cpp`; offline |
| 3.3 | Dirac structure from the orbit shape | 1064–1068; 1125 | `local888.cpp`, `local1065.cpp`; `local1107.cpp` |
| 3.3 | Ps contact and annihilation $=$ LO | 1222; 1229; 1231 | offline; `local1215.cpp`; offline |
| 3.3 | Ps lines, track + QED | 1266, 1270; 1267 | offline; `local1159.cpp`, `local1214.cpp` |
| 3.4 | transition frequency and balance | 882–888; 971–980 | `local882.cpp`–`local888.cpp`; `local971.cpp`, `local979.cpp` |
| 3.4 | $2p$ lifetime | 979; 984; 1156 | `local979.cpp`; `local984.cpp`; `local1153.cpp` |
| 3.4 | jump $2P\to1S$ (Fig. 3) | 1325 | `local1325.cpp` |

Every run has a pre-registration committed to the repository before it was started (`preregNNN.txt`), a run script and
`PROVENANCE.txt`; output archives are in `audits/data/section-NNN/runs/`.

---

## 3. Results

### 3.1. Levels as attractors

The lock $J=n$ holds to $J-n\le2.4\cdot10^{-5}$ in all channels — hydrogen $F=0$ and $F=1$,
positronium p-Ps and o-Ps [949, 1055, 1056]. A start with $J$ between levels drifts towards the nearest one. On track 1116
(local1325, form P) the basin boundary between $n=1$ and $n=2$ lies halfway, at $J_b=1.500$: the zero of the drift rate
between the starts 1.50 and 1.55 falls at 1.5001 for hydrogen $F=0$ and $F=1$ and for o-Ps, and at 1.5002 for p-Ps. The capture
$0.95\to1$ takes there 259 161 a.u. in hydrogen ($F=0$ and $F=1$) and 12 977 a.u. (o-Ps) and 12 965 a.u. (p-Ps) at a $U_0$
20 times larger [1335; Fig. 1b, 2b]. In Ps the capture time is inversely proportional to $U_0$: at $2\cdot10^{-6}$,
$4\cdot10^{-6}$ and $8\cdot10^{-6}$ Ha the product $t\,U_0$ equals 0.05183, 0.05191 and 0.05196 (o-Ps; p-Ps 0.05183, 0.05186,
0.05196; atomic units), exponent 0.998 [1337]. In hydrogen at $2\cdot10^{-7}$, $5\cdot10^{-7}$ and $10^{-6}$ Ha the product is 0.05183, 0.05183 and
0.05184 ($F=0$ and $F=1$ alike, exponent 1.0000), on average 0.11 % less than in Ps [1338]: the capture time from the start 0.95
is about $0.052/U_0$ a.u. despite a different reduced mass and trace width. $U_0$ does not affect the levels, but it sets the time scale
of approaching them. The rate $(dJ/dt)/U_0$ as a function of $J$ is a single curve for hydrogen and Ps, both spin channels and
all $U_0$ (to 1 %): it rises from 0.77 at $J=0.9575$ to 0.99 at $J=0.9925$ and does not have the form
$\sin2\pi(1-J)$ [1339]. The constant 0.052 is the integral of this curve from 0.95 to 0.995. The relation $dJ/dt=U_0J\sin D$ derived below implies the lower bound $U_0t\ge|\ln(J_{cap}/J_0)|$, equal to 0.0463 for $0.95\to0.995$; all 34 runs with capture satisfy it [1351]. In an empty field the time exceeds it by a factor $R$ that depends on the start: 1.135–1.136 (0.85), 1.119–1.120 (0.90 and 0.95), 1.128–1.129 (0.97) and 1.143–1.144 (0.98), the same in all four channels; the excess arises in the first third of the $\ln J$ path, i.e. in the transition from the empty field, and the trace map (below) reproduces this U shape to 0.5–0.9 % near the level and overestimates it by 2.6 % at the start 0.85 [1351, 1352]. The equality for hydrogen and Ps follows from the construction: in the non-relativistic limit the scaling $r\to r/\mu$, $t\to t/\mu$ removes the reduced mass from the prototype equations, and $U_0t$ is invariant under it; the separate masses enter only through terms of order $1/C^2\approx5\cdot10^{-5}$, and spin only through the source phases, not through the forces [1353]. Capture therefore distinguishes neither particle pairs nor a stable state from an annihilating one; the decay of Ps lies outside the prototype. The rate tends to $U_0$ because the phase lag of the field
$D=\arg\psi-\varphi$ tends to $\pm\pi/2$, i.e. to the largest torque of the potential $V=U_0\cos D$: the mean $|\sin D|$ over a cycle rises
from 0.805 at $J=0.9575$ to 0.996 (hydrogen, $F=0$ and $F=1$), 0.987 (o-Ps) and 0.988 (p-Ps) at $J=0.9925$, and the whole torque comes from the field $\psi$ [1341].
The torque on the orbit is, from the form of the force alone, exactly $U_0\sin D\,\partial_\theta\arg\psi$ (the amplitude term vanishes), and the phase gradient of the field along the orbit equals $J$ to 0.41 % (hydrogen $F=0$ and $F=1$ to 0.26 %, o-Ps and p-Ps to 0.41 %); $J$ changes only through this torque (to $5\cdot10^{-5}$ in hydrogen and 0.21 % in Ps), hence $dJ/dt=U_0J\sin D$ [1341, 1343]. The deviation of the gradient from $J$ does not come from the drift of $J$ between traces; its cause is unknown [1343]. The spread of $D$ within a cycle ($|\langle e^{iD}\rangle|=1-0.34(1-J)^2$, the same in hydrogen and Ps) explains only 25–30 % of it in hydrogen and less in Ps; the remainder, $-(0.6$–$1.1)(1-J)^2$, is a real difference of the gradient at the particle position [1346]. It is not produced by the grid: at $DX=W/7.5$ and $W/10$ the remainder in hydrogen ($F=0$, $F=1$) is −0.00200 and −0.00204 against −0.00193 at $W/5$, in o-Ps and p-Ps −0.0033 and −0.0034 against −0.0032 and −0.0033, and it does not depend on $U_0$ [1347]. Nor is it produced by radial motion: the relative amplitude of the radius oscillation within a cycle changes with $U_0$ by a factor of 2.6–2.75 in hydrogen and 0.3–0.4 in Ps, while the mean remainder changes by only 1 % and 18 % [1348]. The cause of the remainder is unknown; it affects the capture time by less than 0.3 %. $D$ itself follows without parameters
from the construction of the field: a trace is deposited with a delay of 0.3 of a revolution, so the field at the particle is the sum of traces from previous revolutions,
each with the source phase of its own moment. This sum, computed from the phase history of the runs, reproduces $D$ per cycle with a median difference of 0.010 rad and $|\sin D|$
in bins to 0.013 in all four channels [1342]. The closed map (the same sum plus the derived $dJ/dt=U_0J\sin D$, start 0.95, empty field)
gives $t\,U_0=0.0523$ against the measured 0.0518 (hydrogen) and 0.0519 (o-Ps), the rate curve to 1.4 % and independence of $U_0$ [1342].
The curve and the constant 0.052 do, however, depend on the start: from the start 0.90 $t\,U_0=0.114$, from the start 0.97 0.029, because the field is empty at the start
and the traces of the first revolutions do not decay. Hydrogen and Ps share the curve because at $W=a_0/2\mu$ the weights of the traces depend only on $J$ [1342]. The constant 0.052 refers to an empty field at the start: in the field left by a $J=1$ orbit (5·10⁴ a.u.) a start from 0.95 is not captured within the run — $J$ stays at 0.9500 ± 0.0001 in hydrogen ($F=0$, $F=1$, up to 3·10⁵ a.u.) and 0.9499–0.9504 in o-Ps and p-Ps (up to 5·10⁴ a.u.), as predicted by the same sum of traces, because the phase of the old field slips relative to the orbit by $2\pi(1-J)$ per revolution and $D$ rotates uniformly ($|\sin D|=0.637=2/\pi$) [1344]. This is not a permanent block but a delay without a threshold: a field from $N=5$, 10, 20 revolutions gives capture after $t\,U_0=0.0961$, 0.1475, 0.2536 in hydrogen ($F=0$ and $F=1$) and 0.0963–0.0962, 0.1474–0.1473, 0.2542–0.2541 in o-Ps and p-Ps, i.e. $t\,U_0\approx0.048+0.0102\,N$, as predicted by the same sum of traces (slope 0.0103–0.0107); for the field of 1344 this would give $t\,U_0\sim81$ in hydrogen and $\sim41$ in Ps [1345]. The halfway boundary depends neither on $n$ nor on $U_0$:
between $n=2$ and $n=3$ the zero of the rate falls at $J_b=2.4999$ and $2.5009$ (hydrogen $F=0$, $F=1$) and $2.5006$ (o-Ps) and $2.4992$ (p-Ps), and in hydrogen
at $U_0=10^{-6}$ Ha the $n=1/2$ boundary lies at 1.4998 ($F=0$) and 1.5001 ($F=1$) [1340]. The torque does not vanish there in every cycle: at the boundary the mean $|\sin D|$ is 0.45–0.49
(we predicted $\le0.1$), while the mean $\sin D$ is close to zero ($|\cdot|\le0.014$), because cycles alternate between $\sin D\approx0$ and $\sin D\approx\pm1$
(observation after the fact) [1341]; this alternation is reproduced by the same sum of traces
(sign-change frequency to 0.009) [1342]. That this pattern, repeating every two revolutions, follows from a phase difference of $\pi$ per revolution relative to both neighbouring levels is
our interpretation; what has been checked is its consequence $J_b=n+\tfrac12$ [1340].
In the simpler line A (program local878, MODE 0, force depending on the field amplitude, $C=137$) the boundary lies at
$J_b\approx1.542$, equally for hydrogen and Ps [1273, 1274]. From below, the level $n=1$
attracts from ~0.38 upwards, and the capture $0.95\to1$ takes $3.84\cdot10^5$ a.u. in hydrogen and $1.93\cdot10^5$ a.u. in Ps,
in agreement with a simple ring model [1275]; the drift rate of line A is shown in Fig. 1 and the course of capture in Fig. 2
[1333]. The energy equals the Bohr energy at the given $J$ to $4.6\cdot10^{-6}$,
independently of $L$ [954]. The locked state is dark, with the factor $R=(\Gamma T/\pi)^2$ [876, 877], when the density $|\psi|^2$ of the field radiates. In the base program (the line from 901) this mechanism is switched off: the particle radiates the full Larmor power and an explicit return (`SAVG 1`) gives it back to $10^{-8}$, so there the darkness is a modelling choice [1402]. The return can be replaced by the source $|\psi|^2$ (`RR 2`): the 1S state is then dark ($8\cdot10^{-11}$ of the Larmor power in hydrogen, $8\cdot10^{-12}$ in Ps), and the locks hold [1403]. A field account instead of the return (the self-reaction pays into the field, the guidance pays back) does not hold hydrogen 1S: the field returns 0.2 % and the orbit falls; in Ps it holds with a 1S shift of ~13–15 GHz, and 2P does not decay by itself [1404]. With a 5–20 times stronger guidance the account also holds hydrogen 1S, at the cost of a shift of −6.9 to −1.4 GHz [1405]. A drag from the "downward" components only does not make 2P decay: the rate from the orbit itself misses (0.18–14.9 ns against 1.600(4) ns), and with the correct rate the lock still holds 2P [1407].

![Fig. 1. Drift rate dJ/dt versus starting J, hydrogen F = 0 and Ps o-Ps; F = 1 and p-Ps identical to 4 digits](figures/prototyp/fig1_dryf.svg)

*Fig. 1.* Drift rate $dJ/dt$ (linear fit from $t=5\cdot10^3$ a.u.) for starts $J$ 0.30–0.90 [1275] and
1.40–1.60 [1273]; program local878, MODE 0, $C=137$. The zero between 1.50 and 1.55 gives $J_b$ = 1.5422 (hydrogen) and
1.5425 (Ps). Hydrogen $F=1$ equals $F=0$, and p-Ps equals o-Ps, to 4 digits; the figure shows $F=0$ and o-Ps.

![Fig. 2. J(t) during capture from the start 0.95, hydrogen F = 0 and Ps o-Ps](figures/prototyp/fig2_wychwyt.svg)

*Fig. 2.* Capture $0.95\to1$ [1275]: the first instant with $|J-1|<0.005$ at 384 367 a.u. (hydrogen $F=0$; $F=1$
384 374) and 193 325 a.u. (o-Ps; p-Ps 193 175).

![Fig. 1b. Drift rate dJ/dt on track 1116, hydrogen F = 0 and o-Ps, basin boundary at 1.500](figures/prototyp/fig1b_dryf_tor1116.svg)

*Fig. 1b.* Drift rate on track 1116 (local1325, form P, MODE 1; circular orbits; fit from $t=5\cdot10^3$ a.u.,
runs to $5\cdot10^4$ a.u., start 0.95 on the window $5\cdot10^3$–$5\cdot10^4$) [1335]. Hydrogen at $U_0=2\cdot10^{-7}$ Ha, Ps at
$4\cdot10^{-6}$ Ha; separate scales. Dotted line: $J_b$ of line A. $F=1$ as $F=0$ and p-Ps as o-Ps to 0.5 % (except
the start 1.50, where the rate is close to zero).

![Fig. 2b. J(t) during capture from the start 0.95 on track 1116, hydrogen F = 0 and o-Ps](figures/prototyp/fig2b_wychwyt_tor1116.svg)

*Fig. 2b.* Capture $0.95\to1$ on track 1116 [1335]: the first instant with $|J-1|<0.005$ at 259 161 a.u. (hydrogen, $F=0$
and $F=1$) and 12 977 a.u. (o-Ps; p-Ps 12 965).

The angular momentum $L=l+\tfrac12$ and the radial action $J_r=n_r+\tfrac12$ are attractors too, if the $\chi$ clock receives
a phase slip of $\pi$ per radial period: with a continuous slip 15 / 15 starts reach the state [1017], with a Maslov
jump 11 / 12 starts in each channel [953]. The memory field does not supply the number $\pi$ itself with the required accuracy of
$10^{-3}$ rad [1018].

**The 1S torus and the number of spins on the orbit.** The clock of the $\chi$ field changes its phase per revolution by $2\pi(J_r-n_T/4+\sum m_s)$, where $n_T$ is the number of turning points per revolution and the sum runs over the spins tied to the rosette (spinor phase, switch SPHI); in all 22 runs this equality holds to $1.3\cdot10^{-5}$ [1358]. The $\chi$ traces of successive revolutions add up only when this phase is a multiple of $2\pi$. A pair with one light spin orbiting a heavier partner (hydrogen, muonium) satisfies this on the circle $L=|\kappa|=1$ (1S$_{1/2}$), while a pair with two equivalent spins (Ps, true muonium) satisfies it only on the Langer ellipse $L=\tfrac12$, $J_r=\tfrac12$, because the sum of two spins $\tfrac12$ is an integer and does not compensate the Maslov step [1354, 1355, 1356, 1357]. The same rule thus selects the spin phase and the shape of the 1S torus (table below); a spinor phase of both Ps particles does not change this, and its rejection stands [1354]. The $\chi$ field does not affect capture on the circle ($R$ of muonium is the same with and without the spinor phase [1355]), but $R$ depends on the shape of the torus: 1.079 for Ps on the ellipse versus 1.119 on the circle [1357]. We judge coherence by the phase per revolution; cch (agreement of the field with the phase at the particle) agrees with it on the circle but not on the ellipse (hydrogen on the ellipse: cch 0.84–0.85 at a phase of $+0.47\cdot2\pi$, and $L$ drifts to 0.53) [1357, 1358]. The rule says which torus is coherent, but the dynamics does not lead to it from every start: from starts $L/J$ 0.6, 0.75 and 0.9 all runs first capture the total action $J=1$ ($J_r+L=1$), after which hydrogen (F = 0 and F = 1) drifts towards the circle ($\Delta L$ from $+0.013$ to $+0.022$), while Ps (o-Ps and p-Ps) drifts towards the ellipse only from the start 0.6 ($L$ 0.573 at the end) and stays put at 0.75 and 0.9 ($L$ 0.746 and 0.900 at the end); the choice of the Ps 1S torus thus remains a condition on the initial state [1361]. Longer runs ($3\cdot10^5$ a.u.) narrow this down: Ps from the start 0.6 reaches $L=0.5000$ and locks $\chi$ (phase per revolution $0.00000\cdot2\pi$, o-Ps and p-Ps), while the start 0.75 does not stay put but drifts towards the ellipse with acceleration ($L$ 0.699 and 0.701 at the end); only the basin of the ellipse remains a condition on the initial state (the start 0.9 stayed put for $6\cdot10^4$ a.u.) [1369]. The start 0.9 does not stay put either: in a run 40 times longer ($2.4\cdot10^6$ a.u.) it drifts towards the circle ($L$ 0.998 o-Ps, 0.9996 p-Ps, $\chi$ incoherent), where the contact density is halved and the lifetime of 283 ns / 250 ps is excluded by the measurement; Ps thus has two 1S attractors in the prototype, the basin boundary lies between the starts 0.75 and 0.9, and the choice of the 1S torus remains a condition on the initial state [1377]. Four intermediate starts narrow the boundary to between 0.81 and 0.84 (classes: ellipse, ellipse, circle, circle in both channels; zero drift at about 0.82–0.83); the start 0.84 first moves back and then leaves towards the circle, so a single saddle separates the two attractors, and near it p-Ps escapes twice as fast as o-Ps [1382]. If Ps formed directly in 1S with a classically statistical shape (weight $L\,dL$ — the same ensemble that gives the 1s momentum distribution at the moment of capture [1370]), 32 % of p-Ps and 31 % of o-Ps would lie above the saddle and the mean lifetime would be 165 ps and 186 ns, a thousand times above the fraction the measurement allows ($2.7\cdot10^{-4}$ and $3.1\cdot10^{-4}$); the engine rule $L=(l+\tfrac12)\hbar$ lands at $\tfrac12$ and gives zero — landing at $(l+\tfrac12)\hbar$ is therefore a condition, provided the state near the circle lasts the whole lifetime (checked up to 58 ps) [1391]. Capture preserves the shape of the orbit ($L/J$ to 0.016 in 20 runs), so an ensemble of starts uniform in $L^2$ gives on the family $J=1$ the momentum distribution of the 1s state (the microcanonical Kepler ensemble, theory, not a reference); the drift that selects the 1S torus, however, contracts this ensemble: $\langle p^4\rangle$ (1s: 5) at $\tau=U_0t=2$ is 2.06 and 2.09 for hydrogen F = 0 and F = 1 and 5.04 for o-Ps and p-Ps at a KS distance of 0.057; Born statistics is thus present only at the moment of capture [1370]. The same ensemble gives exactly $\langle 1/r\rangle=1$, $\langle 1/r^2\rangle=2$ and a mean contact density of 1, but not the positions (1s has 23.8 % of its weight beyond $r=2a_0$, where the orbit never reaches; $\langle r^2\rangle$ 1.75 instead of 3) nor the shape of the decay: the mixture of rates $1/(2L\tau_1)$ gives 1.54 $\tau_1$ in the window $[\tau_1, 5\tau_1]$, excluded by the measurement by thousands of σ in both channels [1392]. In an electric field the same torus averages its static dipole (1.299 $ea_0$) by apsidal precession within 1.4 ps, but the angle of the periapsis is held only by a stiffness of order $\alpha^2$: the polarizability is $2.11\cdot10^4$ a.u. against the measured 4.503(49) a.u. (Schwerdtfeger, Nagle 2019), about 5000 times too large [1394]. The full 3D motion, with the field normal to the orbital plane tilting the orbit, gives an orientation average of $2.54\cdot10^4$ a.u., about 5600 times too large [1396]. The prototype in a static field (drive and $\chi$ lock on) gives in the plane $8.7\cdot10^3$ a.u. for hydrogen and $1.5\cdot10^5$ a.u. for Ps, 0.74–0.91 of the secular model: the lock does not stiffen the periapsis angle [1395]. The rule of allowed tori explains why this term should be absent (at $n=1$ there is no torus $L=3/2$), but the Born correspondence at the midpoint does not give the rest: the Kramers–Heisenberg sum for 1S diverges [1406]. At $n=2$ the same rule allows the intra-shell term and gives quenching of 2S by an electric field in line with the qualitative measurement, while the rigid-periapsis rule would not [1408]. The classical dynamics of the $L=\tfrac12$ torus alone does not give it: in the measured fields $L$ grows only to 0.52, while a photon needs $\lvert L\rvert\ge\hbar$ (threshold 3273 V/cm) [1410]. Every pair has a coherent $\chi$ lock on its own 1S torus, so the lock does not explain the lifetime of a state: muonium has it just like hydrogen, yet decays through the decay of the muon. The contact density from the Kepler orbit of each cycle, $\rho=1/(2L)$ relative to the Quigg–Rosner density, is 1.00007 (p-Ps) and 0.99991 (o-Ps) on the captured Langer torus, and 0.50001 and 0.50219 on the circle (o-Ps on the circle has $J_r=0.0044$); the annihilation rate remains import #11, and the Langer torus only supplies its full density: $\tau$ of p-Ps 125.152 ps (measured 125.142(27) ps, Al-Ramadhan and Gidley 1994) and of o-Ps 142.059 ns (measured 142.037(26) ns, Vallery et al. 2003), twice as long on the circle [1184, 1360].

| pair (channels) | spins on the rosette | torus | $\chi$ phase per revolution / $2\pi$ | $R$ (start 0.95) | coherent | audit |
|---|---|---|---|---|---|---|
| hydrogen ($F=0$ / $F=1$) | 1 (SPHI) | circle $L=1$ | $-0.000013$ | 1.1196 | yes | 1338, 1354 |
| muonium ($F=0$ / $F=1$) | 1 (SPHI) | circle $L=1$ | $-0.000013$ | 1.1196 | yes | 1355 |
| muonium without SPHI | 0 | circle $L=1$ | $-0.5000$ | 1.1196 | no | 1355 |
| Ps (o / p) | 2 (continuous BMT) | circle $L=1$ | $-0.4956$ … $-0.5000$ | 1.1189 / 1.1190 | no | 1335, 1354 |
| true muonium (o / p) | 2 (continuous BMT) | circle $L=1$ | $-0.5000$ | 1.1190 | no | 1356 |
| Ps (o / p) | 2 (continuous BMT) | Langer ellipse $L=\tfrac12$ | $-0.00003$ | 1.0795 / 1.0790 | yes | 1357 |
| hydrogen ($F=0$ / $F=1$) | 1 (SPHI) | Langer ellipse $L=\tfrac12$ | $+0.472$ / $+0.469$ | 1.1734 / 1.0911 | no | 1357 |

### 3.2. Relativity, recoil and the Darwin term

The energy of locked orbits reproduces the Sommerfeld formula at a ratio of 0.9983–0.9998, the apsidal precession at 1.0007–1.0012,
equally for $F=0$ and $F=1$ [906–945]. The recoil of a level is the average of the classical two-body Darwin term over the torus:
in positronium without spin the Barker–Glover term $-342.1674$ MHz is reproduced with a residual of $+0.0021$ MHz [1169]. The part
without spin on track 1116 is the exact two-body Darwin term: 1S $\kappa_0$ $-0.7401$ against Darwin $-0.744$, 2S
$-0.645$ with a residual of $+0.041$ [1263]. The precession of spin and of the orbital plane according to BMT agrees to $6.6\cdot10^{-4}$
(hydrogen and Ps) [904, 959–961].

### 3.3. Lines from the full dynamics

The mean hydrogen line $2P_{3/2}-2P_{1/2}$ over the $F$ components from the dynamics of track 1116 is
10 969.0888 MHz = 2.733066 cm = 45.364506 µeV, $+0.0438$ MHz ($2.9\sigma$) from the measurement of Hagley and Pipkin (1994)
[1163, 1173]. If the spinor phase enters the $\chi$ clock (conditionally, switch SPHI), the orbit $L=|\kappa|=j+\tfrac12$
gives the Dirac structure from the shape of the orbit alone: $n=2$ $-2.23\cdot10^{-3}$ from measurement [1064–1068, 1125].

In positronium the leading order of contact and of virtual annihilation (p-Ps and o-Ps separately) follows from the dynamics of the track as
phase shifts $=$ LO to $10^{-5}$, spin–orbit and tensor to $10^{-3}$ [1222, 1229, 1231]. With the same
QED imports as the engine and without a classical deviation of the track [1266, 1267, 1270]:

| line | track + QED | from measurement |
|---|---|---|
| 1S–2S o-Ps | 1 233 607 221.062 MHz = 243.020998 nm = 5.10178953 eV | $+4.662$ MHz, $+1.5\sigma$ (Fee et al. 1993) |
| HFS 1S | 203 392.916 MHz = 1.4740 mm = 841.1655 µeV | $+3.816$ MHz, $+5.2\sigma$ (Ritter et al. 1984); $-1.284$ MHz, $-0.6\sigma$ (Ishida et al. 2014) |
| $\nu_0$ o-Ps $n=2$ | 18 498.422 MHz = 16.2064 mm = 76.5033 µeV | $-2.60$ MHz (Gurung et al. 2020) |
| $\nu_1$ | 13 012.628 MHz = 23.0386 mm = 53.8159 µeV | $+0.21$ MHz (Hagena et al. 1993) |
| $\nu_2$ | 8 626.925 MHz = 34.7508 mm = 35.6781 µeV | $-1.02$ MHz (Sheldon et al. 2023) |

The prototype lines are then equal to the engine lines to 0.06 MHz [1267, 1270]: the track dynamics carries the whole classical part
of order $\alpha^4$, and the higher orders remain imports.

### 3.4. Transition and photon jump

The beat of the field copies of two levels gives a $2\to1$ transition frequency equal to $E_2-E_1$ to $10^{-5}$, and the photon energy
equals $|\Delta E|$ to $2\cdot10^{-5}$ [882–888, 971–980]. The hydrogen $2p$ lifetime depends on the construction of the copy
(seven constructions give 0.34–2.27 × the measurement); at $W=a_0/(2\mu)$ with a common guiding field it is
0.976 × 1.600 ns (F = 0 = F = 1), Ps 0.983 × 3.19 ns (QM) — this is a conditional result [979, 984, 1156].

In audit [1325] we performed the jump $2P\to1S$ without a latch: the 1S orbit starts in the field and with the phases left by
a long run in the $2P$ state, and it is compared with the same orbit in an empty field. The $n=1$ lock holds in all
four channels: $\langle J\rangle-1$ is $+2.1\cdot10^{-8}$ for hydrogen $F=0$, $+1.0\cdot10^{-7}$ for $F=1$
(the old trace does not reach the 1S orbit), $+1.6\cdot10^{-8}$ for p-Ps and $+6.2\cdot10^{-5}$ for o-Ps (the trace overlaps the
orbit). In positronium the old trace shifts the 1S level by $-3.08$ MHz $=-0.0127$ µeV (o-Ps) and $-2.80$ MHz
$=-0.0116$ µeV (p-Ps), decreasing in time, less than the level drift in a run without a jump ($-198$ MHz between the halves
of the window). Setting the state after the photon, which the model engine does by definition, therefore replaces nothing that motion in the
field would not give by itself. The course of $J-1$ in the four channels is shown in Fig. 3 [1333].

![Fig. 3. J − 1 after the jump 2P → 1S, four channels, jump versus empty field](figures/prototyp/fig3_skok.svg)

*Fig. 3.* $J-1$ after the jump $2P\to1S$ (track 1116) in the field left by $2P$ (solid line) and in an empty field (dashed
line), means over 300 time bins [1325]. In hydrogen the curves coincide; in Ps the trace of the $2P$ field changes
the oscillation amplitude, while the mean over the window $1$–$3\cdot10^5$ a.u. stays at $1.6\cdot10^{-8}$ (p-Ps) and
$6.2\cdot10^{-5}$ (o-Ps).

---

## 4. What the dynamics does not give

The quantization scale is put in by hand, just as in droplets the Faraday wavelength sets the orbit radii. The prototype has
6 numbers (8 with the guidance variant), 5 rules, one function and one form of guidance [1181]:

- the target $2\pi n$ (principle I) — the dynamics gives attraction to the target, not the target itself [871, 872]; in the literature reviewed (stochastic mechanics, SED, Couder droplets) the integer winding of the phase has partial answers, while the scale $\hbar$ is always a parameter [1366];
- the slip $\pi$ per radial period — a number from the wave equation, its transfer to the source is put in [1018, 1178, 1180];
- $9/8$ and $\pi/C^2$ — conditionally from orbits $L=|\kappa|$, without transfer to the engine [1125–1135, 1138];
- $\langle\mathbf S_1\cdot\mathbf S_2\rangle=+\tfrac14,-\tfrac34$ — the spin length; $2/3$ of the contact is classical [955, 1179];
- the 2 of virtual annihilation (o-Ps only) — QED [427, 1019];
- angular algebra of rule Q with quantum lengths — o-Ps $n=2$ only [1222, 1238];
- the singlet rule $S=0$ — p-Ps $2^1P_1$ only [1211–1213];
- SPS, the $\Delta l$ rule and the shape of the state — principle II [955, 981–984, 990].

The Born rule (principle III) does not follow from the field either: in the two-dimensional prototype the winner among the start modes matches
Born in 4 of 24 trials [1054]. Nor does a hidden phase give the moment of an event: shifting both clocks at the start changes a run only at rounding level (a U(1) symmetry), the relative phase $\arg\langle\psi e^{-i\phi}\rangle$ seen by the guidance locks near zero for every initial mean anomaly (16 Ps and 8 hydrogen starts, each channel separately), and only the absolute phase, invisible to the dynamics, is uniform over the ensemble [1376]. The $2p$ lifetime is conditional (construction of the copy), and the guidance form P was chosen by the
author [1116]. The prototype is planar: the fields $\psi$ and $\chi$ lie on a grid in the orbital plane, and the quasi-3D mode rotates them together with the plane (a co-moving field) while silently dropping the spinor phase of hydrogen (since version local1365 such a combination stops with an error [1365]). With the spin tilted by 60° the hydrogen plane turns by 8.9 rad during a run (Ps by 1.8 rad), so a field in the laboratory frame would differ from the co-moving one; a 3D grid takes 33 MB, but depositing a trace costs 21.4 times more. The dimension of the fields does not change the assessment of the transfer to the engine [904, 1324, 1362]. The prototype does not give the annihilation rate: it only supplies the full contact density on the Langer torus, while the vertex $\kappa=4\pi$, the Ore–Powell factor and the moment of decay follow from classical dynamics neither in the prototype nor in the engine [1360, 1363]. Feeding the engine rule with the contact density of each cycle gives a lifetime consistent with the measurement only on the Langer ellipse (p-Ps 125.178 and 125.145 ps, o-Ps 142.088 and 142.050 ns); on the drifting tori the contact is smaller and the measurement excludes them, while the weight lost before the lock depends on the window $U_0$ [1378]. The measurement allows $L-\tfrac12$ in about $[-2.9,\,+1.4]\cdot10^{-4}$ (p-Ps) and $[-2.1,\,+1.5]\cdot10^{-4}$ (o-Ps); after a slow drift the prototype torus stands at $+1.2\cdot10^{-5}$ (o-Ps) and $-6.8\cdot10^{-5}$ (p-Ps), while after a fast capture it librates with an amplitude of about $10^{-3}$ [1379]. The residual does not depend on $U_0$ over a factor of sixteen ($10^{-6}$–$1.6\cdot10^{-5}$ Ha): the slope is consistent with zero in both channels, and the o-Ps − p-Ps difference is $+8.000(30)\cdot10^{-5}$ at every $U_0$; it is a property of the torus (the phase condition with spin), so the lifetime measurement does not bound $U_0$ [1381]. Both parts of the residual are relativistic: at $C$ = 137, 194 and 274 the channel difference obeys $C^2(d_{\rm o}-d_{\rm p})=1.51$–$1.54$, i.e. it equals $1.50(23)\,\alpha^2$, and the common part also falls like $1/C^2$; in the limit $C\to\infty$ the Ps torus is exactly $L=\tfrac12$ in both channels, and whether the shift is physics beyond the imported $\tau_1$ or double counting remains open [1383]. It is double counting: import #11 carries the full order $\alpha^2$ of the rate, channel-dependent (p-Ps $+10.36\,\alpha^2$, o-Ps $+2.93\,\alpha^2$), and the torus shift ($+2.36$ / $-0.65\,\alpha^2$, without the logarithm $\ln\alpha^{-1}$) cannot replace it, since p-Ps would move $2.7\sigma$ away from the measurement; the lifetimes stay with the import, and the torus shift is a property of the prototype, not a prediction [1384]. The stability of 1s is thus decided in four steps: the lock threshold (common to all pairs, blind to spin), the capture (the same for all pairs), the choice of the torus (a condition on the initial state) and the decay channel of principle IV, which only particle–antiparticle pairs of the same kind have — hydrogen, antihydrogen and muonium are stable in the model, Ps and true muonium are not [1385].

---

## 5. Place among pilot-wave work

Features: C1 3D two-body Coulomb atom; C2 self-written field with memory and levels as attractors; C3 relativity and
retardation; C4 spin and BMT; C5 comparison with atomic measurements; C6 transitions and the photon jump [1331].

| work | C1 | C2 | C3 | C4 | C5 | C6 |
|---|---|---|---|---|---|---|
| Fort et al., PNAS 2010 (Coriolis, 2D) | NO | YES | NO | NO | NO | NO |
| Perrard et al., Nat. Commun. 2014 (harmonic, 2D) | NO | YES | NO | NO | NO | NO |
| Tambasco et al., Chaos 2016 (2D $1/r$ force) | partly | YES | NO | NO | NO | NO |
| López, Valani 2024/25 (megastable attractors, 2D) | NO | YES | NO | NO | NO | NO |
| HQFT: Dagan, Durey, Darrow, Bush 2020–2024 | NO | partly | YES | NO | NO | NO |
| Jamet, Drezet, Chaos 2021 (Bohr atom, imposed field) | partly | NO | partly | NO | NO | NO |
| this model (track 1116) | YES | YES | YES | YES | YES | YES |

---

## 6. Conclusions

A field written by the orbit itself turns the levels of a two-body Coulomb atom into attractors of the dynamics. The same dynamics
carries the whole classical part of the structure of order $\alpha^4$ — relativity with recoil, the exact two-body Darwin term,
spin precession — as well as the transition frequency, and the state after a photon jump holds without a latch. The quantum numbers that
have to be put in are exactly those which in droplets are set by the external wave scale: the target $2\pi n$, the Maslov half,
the contact coefficients and the shape of the state. The model thus shows where the boundary runs between what, in the quantization of
an atom, is dynamics of phase memory, and what remains a rule.

---

## References (measurements and comparison work)

- Bickel W. S., Goodman A. S., Phys. Rev. 148, 1 (1966) — hydrogen 2p lifetime 1.600(4) ns.
- Fee M. S. et al., Phys. Rev. Lett. 70, 1397 (1993) — positronium 1S–2S.
- Fort E., Eddi A., Boudaoud A., Moukhtar J., Couder Y., PNAS 107, 17515 (2010).
- Gurung L. et al., Phys. Rev. Lett. 125, 073002 (2020) — positronium $\nu_0$; Hagena D. et al., Phys. Rev. Lett. 71, 2887 (1993) — $\nu_1$; Sheldon R. E. et al., Phys. Rev. Lett. 131, 043001 (2023) — $\nu_2$.
- Hagley E. W., Pipkin F. M., Phys. Rev. Lett. 72, 1172 (1994) — hydrogen $2P_{3/2}-2P_{1/2}$.
- Ishida A. et al., Phys. Lett. B 734, 338 (2014); Ritter M. W. et al., Phys. Rev. A 30, 1331 (1984) — positronium 1S HFS.
- Jamet P., Drezet A., Chaos 31, 103120 (2021), arXiv:2106.08997.
- López Á. G., Valani R. N., “Megastable quantization in generalized pilot-wave hydrodynamics”, arXiv:2410.12849 (2024).
- Perrard S., Labousse M., Miskin M., Fort E., Couder Y., Nat. Commun. 5, 3219 (2014).
- Tambasco L. D., Harris D. M., Oza A. U., Rosales R. R., Bush J. W. M., Chaos 26, 103107 (2016).
- Dagan Y., Bush J. W. M., C. R. Mécanique 348, 555 (2020).
- Darrow D., Bush J. W. M., Symmetry 16, 149 (2024); Durey M., Bush J. W. M., Front. Phys. 8, 300 (2020).
