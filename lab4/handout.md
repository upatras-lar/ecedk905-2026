# Lab 4 — Model predictive control of the pendulum

**Applied Optimal Control — laboratory handout 4 of 4 · groups of 2–3**

**Prerequisites:** Lab 1 rig card and motor calibration; Labs 2 and 3 completed, including all the `Pendulum_lar` TODOs (measurement, torque command, mode switching, linearization and discretization). Bring your rig card, your Lab 3 library and your Lab 3 gains. The theory follows *Lecture 5: Model Predictive Control & Nonlinear Trajectory Optimization* and uses its notation.

## Learning goals

By the end of this lab you should be able to:

- state the Bellman recursion and explain why a value function gives a feedback policy while a single plan does not;
- write the finite-horizon constrained MPC problem with $H$ state knots and $H-1$ controls, including the terminal cost $V_H$ from the Lab 3 DARE;
- condense the prediction model into the quadratic program $\min_U U^THU+2\mathbf g^TU$ with a torque box, and solve it with warm-started projected Gauss–Seidel iterations;
- explain why the DARE terminal cost makes the first MPC input equal to the LQR input far from the limits, and why replacing it by $Q$ makes the horizon matter;
- measure how the horizon and the number of sweeps change the solve time, and compare it with the 10 ms control period;
- explain why, at 3 V / 24.6 mN·m limits, this linear MPC is a local balancing/recovery controller that still needs the Lab 2 swing-up (or your hand), and why a stronger simulated actuator can remove that need without changing the controller.

## Safety and stop procedure

The pendulum can swing and spin quickly, and the motor remains energized during a run. Clear the area and keep hair, cables and fingers away from the arm. Know the stop command: send `x` in the Serial Monitor to command 0 V. Begin with the Lab 1 voltage limit and instructor-approved settings. For the first sign check use `MOTOR_VOLTAGE_LIMIT = 1.0` V; do not go upright until the sign of the response is confirmed. Do not raise the limit above the approved value.

For every run, place the pendulum hanging and at rest before sending `s`. In the upright runs without the swing-up you lift the pendulum by hand: move slowly, hold the arm near the hub, and let go gently once the controller has taken over.

## 1. Theory

### 1.1 From a value function to a controller

A plan specifies the whole input sequence $u_{1:H-1}$ for **one** initial state. A policy $\pi_k(\mathbf x_k)$ reacts to the state that is actually measured. The Bellman principle says that the tail of an optimal trajectory is itself optimal for the subproblem that starts at its current state and time. With an additive cost and a state that contains everything needed to predict the future,

$$
V_H(\mathbf x)=\ell_F(\mathbf x),\qquad
V_k(\mathbf x)=\min_{u\in\mathcal U_k(\mathbf x)}
\Big[\ell_k(\mathbf x,u)+V_{k+1}\big(f_k(\mathbf x,u)\big)\Big],
\qquad
\pi_k(\mathbf x)=\operatorname*{arg\,min}_{u\in\mathcal U_k(\mathbf x)}
\Big[\ell_k(\mathbf x,u)+V_{k+1}\big(f_k(\mathbf x,u)\big)\Big],
$$

with $k=H-1,\dots,1$. The minimizing input is a feedback policy. The costate along an optimal trajectory is the gradient of that value function, $\lambda_k=\nabla_{\mathbf x}V_k(\mathbf x_k^*)$; for LQR, $V_k(\mathbf x)=\tfrac12\mathbf x^TP_k\mathbf x$ and $\lambda_k=P_k\mathbf x_k^*$.

LQR solves this recursion in closed form for a quadratic value function and an unconstrained input. MPC instead evaluates the minimizing input **online**, at the measured state, by solving a finite-horizon optimization problem. That is how it accommodates an input set $\mathcal U$ without changing the model.

![At every 10 ms sample the controller solves from the measured state, applies only the first optimized input, measures again and re-solves.](images/mpc_receding_horizon.png)\
**Receding horizon simulation example (upright, released 0.4 rad from the top, dashed lines are the open-loop prediction made at the marked sample, solid line is what was actually executed). The first plan is not the one used at the next sample: feedback comes from repeating the optimization, not from following the whole sequence.**

### 1.2 The linear model and the constrained MPC problem

As in Lab 3, $\theta=0$ is hanging, $\theta=\pi$ is upright, and the torque $\tau$ increases $\theta$. Use the state $x=[\theta,\omega]^T$ and the reference point for the equilibrium,

$$
\mathbf x_r=\begin{bmatrix}\theta_{eq}\\0\end{bmatrix},\qquad u_r=0,
\qquad
\Delta\mathbf x=\begin{bmatrix}\Delta\theta\\\omega\end{bmatrix},\quad \Delta\theta=\operatorname{wrap}(\theta-\theta_{eq}),\quad \Delta u=u-u_r=u,\quad u=\tau .
$$

The exact zero-order-hold model of Lab 3 is the deviation model

$$
\Delta\mathbf x_{k+1}=A\,\Delta\mathbf x_k+B\,\Delta u_k,\qquad
A=e^{A_cT_s},\qquad B=\Big(\int_0^{T_s}e^{A_cs}ds\Big)B_c .
$$

The wrap is applied to the **difference** $\Delta\theta$; $\theta$ itself is continuous and may grow over multiple turns.

MPC chooses $H$ state knots and $H-1$ controls from the measured deviation $\Delta\mathbf x_1=\Delta\mathbf x_{\mathrm{meas}}$:

$$
\boxed{\;
\min_{\Delta\mathbf x_{1:H},\,\Delta u_{1:H-1}}\;
\mathcal J=\sum_{k=1}^{H-1}\Big(\tfrac12\Delta\mathbf x_k^TQ\,\Delta\mathbf x_k+\tfrac12\Delta u_k^TR\,\Delta u_k\Big)
+\tfrac12\Delta\mathbf x_H^TP_H\Delta\mathbf x_H
}
$$

$$
\text{s.t.}\quad \Delta\mathbf x_1=\Delta\mathbf x_{\mathrm{meas}},\qquad
\Delta\mathbf x_{k+1}=A\Delta\mathbf x_k+B\Delta u_k,\qquad
\Delta u_k\in\mathcal U,\quad \Delta\mathbf x_k\in\mathcal X
$$

We can write this as a QP. The pendulum sketch uses $\mathcal U=[-u_{\max},u_{\max}]$ for the deviation input and no state bounds ($\mathcal X=\mathbb R^2$). The stage weights are those of the Lab 3 LQR (there `LQR_Q_ANGLE`, `LQR_Q_SPEED`, `LQR_R_SCALE`),

$$
Q=\begin{bmatrix}\texttt{Q\_ANGLE}&0\\0&\texttt{Q\_SPEED}\end{bmatrix},
\qquad R=\dfrac{\texttt{R\_SCALE}}{\tau_{\max}^2},
\qquad \tau_{\max}=k\,U_{\max},
$$

and $u_{\max}=\texttt{MPC\_TORQUE\_FRACTION}\cdot\tau_{\max}$. The factor $\tfrac12$ on the cost does not change the minimizer, but it makes $P_k$ the curvature of $V_k$.

**Why not just clip an LQR command?** Clipping respects the actuator bound but was not part of the optimization: an unconstrained LQR asks for a torque it cannot deliver, and the prediction used for the next sample is wrong. MPC predicts with the bounded inputs it will actually apply. For the pendulum with *only* a torque box, the two closed loops turn out to be very close (below); the difference becomes important with state constraints, time-varying references or an inexact terminal cost.

![With only a torque bound and the exact DARE terminal cost, clipped LQR and MPC give almost the same closed-loop response; this is a useful sanity check, not a failure of the solver.](images/mpc_clipping_vs_mpc.png)\
**The same torque box ($u_{\max}=0.3\tau_{\max}$) and the same $R$ for both runs, upright, released 0.12 rad from the top with a 1 rad/s push at 0.5 s. The clipped-LQR and converged-MPC curves nearly coincide (example simulation with horizion $N=6$): with an exact terminal value and no state constraint, clipping is an accurate approximation.**

### 1.3 Terminal cost: the unseen future

The explicit prediction covers only $H-1$ steps; $V_H(\Delta\mathbf x_H)=\tfrac12\Delta\mathbf x_H^TP_H\Delta\mathbf x_H$ stands for the optimal cost of the remaining, unmodelled tail. For unconstrained LQR the exact value is $V_\infty(\Delta\mathbf x)=\tfrac12\Delta\mathbf x^TP_\infty\Delta\mathbf x$, with $P_\infty$ the fixed point of the Riccati recursion from Lab 3:

$$
P=Q+A^TP(A-BK),\qquad K=(R+B^TPB)^{-1}B^TPA .
$$

Using $P_H=P_\infty$ has a striking consequence: at any knot, the optimal action is $\pi_k(\Delta\mathbf x)=-K\Delta\mathbf x$ regardless of the remaining horizon, so the **first MPC deviation input is the LQR deviation input** when no constraint is active. The applied torque is $u=u_r+\Delta u=\Delta u$. A short horizon is then exact, not merely approximate. If instead you put $P_H=Q$, the tail is truncated incorrectly and the horizon matters: a short horizon barely brakes, a long one approaches LQR.

![Exact terminal cost removes the horizon dependence; truncating the tail with P_H = Q makes the horizon matter.](images/mpc_terminal_cost.png)\
**Top: first input at $\Delta\theta=0.1$ rad, $\omega=0$ for horizons $N=1,\dots,10$. With $P_H=P$ from DARE it is $-13.38$ mN·m for every $N$ (the LQR value); with $P_H=Q$ it moves from $-0.21$ to $-8.14$ mN·m. Bottom: the corresponding linear-model rollouts ($N=1,3,6$).**

![At every horizon the simulation's MPC (terminal P) returns the same closed-loop response far from the limits; the torque box alone does not change that.](images/mpc_horizon_sweep.png)\
**Upright recovery from $\Delta\theta_0=0.1$ rad with $u_{\max}=0.3\tau_{\max}$, horizons $N=1,3,6,10$: the responses almost overlap. What *does* change with $N$ is the time spent solving the QP (Section 1.6).**

Tracking a constant reference needs an equilibrium pair. A reference must satisfy $\mathbf x_r=A\mathbf x_r+B u_r$ and the cost must be written on $\Delta\mathbf x=\mathbf x-\mathbf x_r$ and $\Delta u=u-u_r$; the MPC problem above does exactly that. For the pendulum both equilibria have $u_r=0$ (no torque is needed to hold them in the model), which is why the sketch can use $Q$ and $R$ without offsets.

### 1.4 Condensed quadratic program

We optimize only the deviation-input sequence $U=[\Delta u_1,\dots,\Delta u_N]^T$, where $N=H-1$ is the horizon of the sketch (`MPC_HORIZON`). The prediction starts from the measured deviation $\Delta\mathbf x_0$. The sketch stores the one-based input $\Delta u_i$ in the zero-based array `u[i-1]`. The predicted deviations follow from the model, with $\mathbf m_i=A^iB$,

$$
\Delta\mathbf x_k=A^k\Delta\mathbf x_0+\sum_{i=1}^{k}\mathbf m_{k-i}\Delta u_i,\qquad k=1,\dots,N .
$$

Substituting into the cost eliminates the states. With $Q_k=Q$ for $k<N$ and $Q_N=P_H$, twice the cost $\mathcal J$ is, apart from a constant that does not depend on $U$, the quadratic program

$$
\boxed{\;\min_U\;U^THU+2\,\mathbf g^TU,\qquad
\mathbf g=F\Delta\mathbf x_0,\qquad -u_{\max}\le\Delta u_i\le u_{\max},\quad i=1,\dots,N\;}
$$

$$
H_{ij}=R\delta_{ij}+\sum_{k=\max(i,j)}^{N}\mathbf m_{k-i}^TQ_k\mathbf m_{k-j},
\qquad
F_i=\sum_{k=i}^{N}\mathbf m_{k-i}^TQ_kA^k\quad(\text{row } i \text{ of } F),\quad i,j=1,\dots,N.
$$

This is exactly the QP formulation: $\min_z\tfrac12z^T\mathcal Hz+\mathbf q^Tz$ with $z=U$, $\mathcal H=2H$ and $\mathbf q=2\mathbf g$: the same minimizer. Only $HU+\mathbf g$ (half the gradient) matters for the solver. `MyMpc::build()` (Task 4.1) forms $H$ and $F$ once for the selected equilibrium (at start-up and after the keys `1` / `2`), from the given powers $\texttt{Ap}[k]=A^k$ and responses $\texttt{m}[i]=A^iB$. $H$ is symmetric and positive definite ($R>0$).

### 1.5 Warm start and projected Gauss–Seidel

To solve the condensed box-constrained quadratic program without the memory or computational overhead of matrix factorizations, the controller uses **projected Gauss–Seidel (PGS)**—also known as projected coordinate descent. Rather than solving for the entire deviation-input sequence simultaneously, PGS iterates sequentially over each horizon step $i = 1, \dots, N$, minimizing the objective along one deviation input at a time while holding the others fixed and immediately clamping the result to the actuator torque limits. Because each updated $\Delta u_i$ is used right away in the subsequent steps of the same pass, a single sweep rapidly propagates state-cost couplings across the prediction horizon.

At each control period the sketch shifts the previous plan by one step, $\Delta u_i\leftarrow\Delta u_{i+1}$ for $i=1,\dots,N-1$ (the last entry is held), computes $\mathbf g=F[\Delta\theta,\omega]^T$, and performs `MPC_SWEEPS` sweeps of coordinate updates (Task 4.2):

$$
r_i=g_i+\sum_{j=1}^{N} H_{ij}\Delta u_j,\qquad
\Delta u_i\leftarrow\operatorname{clip}\!\left(\Delta u_i-\frac{r_i}{H_{ii}},-u_{\max},u_{\max}\right),\qquad i=1,\dots,N .
$$

Each update minimizes the quadratic exactly along one coordinate while respecting the box; $H_{ii}\ge R>0$ so the step is well defined. The warm start makes a few sweeps enough after the shift; without it a fresh solve needs many more. Only the first deviation input $\Delta u_1$ is applied; because $u_r=0$, this is also the torque $u_1$. The sketch empties the plan (`reset()`) when a run starts, when the equilibrium changes and while the swing-up is in control, so the balance never warm-starts from a stale plan.

![More sweeps remove the coordinate-descent error; the solve time grows roughly linearly with the sweep count (PC timing shown).](images/mpc_sweeps_solve_time.png)\
**First input from a cold start and mean PC solve time, for the test state of `compareSolvers()` (upright). The four-sweep default is a compromise; 16–60 sweeps are essentially the converged QP solution.**

![Terminal P gives the same policy as clipped LQR; replacing it by Q changes the policy everywhere, not only at saturation.](images/mpc_policy_saturation.png)\
**First input versus angle deviation at $\omega=0$. The blue MPC curve with the DARE terminal cost lies on top of the clipped-LQR curve (saturation at $\Delta\theta\approx\tau_{\max}/K_\theta\approx10.5^\circ$; at $0.3\tau_{\max}$, $\Delta\theta\approx3.2^\circ$). The yellow curve uses $P_H=Q$ instead and is different for every $\Delta\theta$.**

### 1.6 Computation and memory

![The online solve grows with horizon and sweeps; the 10 ms budget must cover the FOC update, the sensor read and logging as well.](images/mpc_compute_time.png)\
**Simulation MPC controller time, hanging equilibrium, 10 ms control period. In the simulation, $N=6$ with 4 sweeps takes about 55 µs on a CPU (worst about 170 µs); 60 sweeps take about 0.75 ms. On the Arduino UNO the same algorithm should be slower.**

### 1.7 Why this MPC still needs a swing-up helper

The model $A,B$ is a linearization at one equilibrium. Away from it, $\sin\theta$ is not linear. At the default 3 V limit, $\tau_{\max}=24.6$ mN·m $=0.465\,G$, so no torque can hold the pendulum horizontal. Started at the bottom with the upright reference, the linear MPC saturates, tilts the pendulum and settles near the tilted equilibrium at about 0.48 rad from hanging; it never reaches the top, exactly like the LQR of Lab 3. On this hardware it is therefore a **local** balancing and recovery controller.

This is a consequence of the local model and the 0.465 $G$ limit, not a proof that linear MPC can never swing up. In simulation, with a stronger actuator and the same linear MPC, the saturated torque can pass horizontal, and the model becomes accurate again near the top: from rest at the bottom the same controller then reaches upright and balances, without a helper. The optional experiment in Section 3.6 shows this with 45–53 mN·m. It is **simulation only**; on the hardware the approved voltage limit and the swing-up helper stay unchanged.

![Linear MPC alone, started at the bottom with the upright reference: the torque saturates and the pendulum only tilts.](images/mpc_upright_no_swingup.gif) ![The same, 0.5× slow motion.](images/mpc_upright_no_swingup_slow.gif)\
**Upright MPC alone, started at the bottom (example simulation, $\tau_{\max}=0.46\,G$): the torque saturates, the pendulum swings to about 0.94 rad and settles tilted near $\arcsin(\tau_{\max}/G)\approx0.48$ rad; it never reaches the top (left: real time; right: 0.5× slow motion).**

The upright MPC therefore needs the pendulum to arrive near the top, inside the capture region of `pendulum.updateMode()`. As in Lab 3, the sketch offers two ways, selected by `USE_SWING_UP` (key `u`): your hand (`USE_SWING_UP 0`), or the energy swing-up of Lab 2 (`USE_SWING_UP 1`, given in the sketch as the `SwingUp` helper).

### 1.8 Summary: from the pendulum model to MPC control

```mermaid
flowchart TB

    subgraph TOP[" "]
        direction LR
        A["Nonlinear pendulum<br/><br/>$$\quad J\\ddot\\theta=u-b\\dot\\theta-G\\sin\\theta$$"]
        B["Discrete deviation model<br/><br/>$$\quad \\Delta x_{k+1}=A \\Delta x_k+B \\Delta u_k$$"]
        C["Terminal cost<br/><br/>$$\quad P=\\mathrm{DARE}(A,B,Q,R)$$"]

        A -->|"Jacobian + ZOH (Lab 3)"| B
        B -->|"Riccati (Lab 3)"| C
    end

    subgraph BOTTOM[" "]
        direction LR
        D["Condensed QP at every sample<br/><br/>$$\quad \\min_U\\,U'HU+2g'U,\\; g=F\\Delta x_{meas}$$"]
        E["Gauss-Seidel + torque box<br/><br/>$$\quad \\Delta u_i\\leftarrow\\mathrm{clip}(\\Delta u_i-r_i/H_{ii})$$"]
        F["Motor torque<br/><br/>$$\quad \\tau_k=u_r+\\Delta u_0^{*}=\\Delta u_0^{*}$$"]

        D --> E --> F
    end

    TOP -->|"$\\Delta x_{meas}$ and $P_H$"| BOTTOM
    BOTTOM -->|"apply first input, measure, shift, repeat"| TOP
```

## 2. The library and the sketch

### 2.1 Your `Pendulum_lar` library (no new TODOs)

This lab adds no library TODOs. Use **the same library copy you completed in Labs 2 and 3** (normally in `libraries/` of your Arduino folder). A fresh copy of the course libraries is in `libs/` of this folder; it is the same as the one of Lab 3 and contains the Lab 2 and Lab 3 TODOs too: if you start from it, complete them first. The sketch uses these functions of your library:

| File | Function | Used for |
|---|---|---|
| `PendulumModel.cpp` | `setParameters()`, `energy()` | the model; the swing-up helper |
| `PendulumModel.cpp` | `discretizeUpright(Ts, Ad, Bd)`, `discretizeAt(0, Ts, Ad, Bd)` | the model $A$, $B$ of the LQR (terminal cost) and of the MPC |
| `Pendulum_lar.cpp` | `update()`, `applyTorque()`, `updateMode()` | the measured $\theta$, $\omega$; the torque command with the Coulomb feed-forward; the swing-up ↔ balance switching |

The sketch also needs `FOC_lar` with back-EMF compensation (`USE_BACK_EMF_COMP 1`) and the Coulomb compensation (`USE_COULOMB_COMP 1`), so the design model is $J\ddot\theta+b\dot\theta+G\sin\theta=\tau$ with the mechanical $b$, as in Lab 3.

### 2.2 The sketch `pendulum_mpc_control`

Open `sketches/pendulum_mpc_control/pendulum_mpc_control.ino`.

- **Given:** the settings (`#define`s), the discrete LQR `DiscreteLqr` (the DARE of Lab 3: it gives the terminal cost $P$ and the LQR baseline $K$), the energy swing-up helper `SwingUp` (the Lab 2 law), the start of `MyMpc::build()` (the powers `Ap` and the responses `m`), `compareSolvers()`, `setup()`, `loop()`, the prints, the serial keys (`printHelp()`, `handleCommands()`, `printState()`) and the CSV logging. In the `#define`s enter your rig-card values and the two `STORED_...` alignment lines.
- **Yours** (marked `TODO`, with step-by-step instructions in the comments):

| Task | Where | What it must do |
|---|---|---|
| 4.1 | `MyMpc::build()` | from `Ap` ($A^k$), `m` ($A^iB$), $Q$, the terminal cost $P$ and $R$, fill the symmetric condensed Hessian $H$ and the matrix $F$ of 1.4, empty the plan, return `true` |
| 4.2 | `MyMpc::solve()` | shift the warm start, compute $\mathbf g=F[\Delta\theta,\omega]^T$, run `sweeps` projected Gauss–Seidel sweeps with the torque box of 1.5, return $\Delta u_1$ (the torque, since $u_r=0$) |
| 4.3 | no code | check your solver with the `compareSolvers()` print-out (60 sweeps and LQR) and measure the solve time for several horizon/sweep settings |

**Settings.** `BALANCE_CONTROLLER` selects the balance law: 1 = your MPC, 2 = your MPC with 60 sweeps (the converged QP), 3 = the LQR baseline; the three use the same torque limit $u_{\max}$. `MPC_HORIZON` (default 6), `MPC_SWEEPS` (default 4), `MPC_TORQUE_FRACTION` (default 1.0) and `MPC_MAX_N = 8` are the MPC settings. `Q_ANGLE`, `Q_SPEED`, `R_SCALE` are the weights of 1.2. `CAPTURE_ANGLE` / `RELEASE_ANGLE` keep the Lab 2 hysteresis.

**Serial commands.** `s` starts a run (the pendulum must hang at rest: that is $\theta=0$) and `x` stops it (0 V); a run also stops by itself after `RUN_TIME_S` = 20 s. `1` / `2` select the hanging / upright equilibrium and rebuild the controllers (`EQUILIBRIUM` only sets the value at power-up). `u` switches the swing-up helper on and off (`USE_SWING_UP` sets it at power-up). `p` pauses the CSV log, `h` prints the list.

**Logging (optional).** Close the Serial Monitor and capture a run with `python tools/plot_log.py --port /dev/ttyUSB0 --out run.csv` (on Windows use your port, e.g. `COM3`); the script sends `s`, saves the CSV and plots it. The `mode` column is 1 while the MPC (or the LQR) is in control. The summary and phase portrait of the script assume the **upright** reference; for the hanging run read the raw CSV.

## 3. Implement and test

### 3.1 Tasks 4.1 – 4.3

1. **Task 4.1:** `MyMpc::build()`. For $i=0,\dots,N-1$ and $j=i,\dots,N-1$:
   1. $H_{ij}=R\,\delta_{ij}+\sum_{k=j+1}^{N}\mathbf m_{k-1-i}^TQ_k\mathbf m_{k-1-j}$, with $Q_k=Q$ for $k<N$ and $Q_N=P$; then $H_{ji}=H_{ij}$;
   2. for each $j$: $F_j=\sum_{k=j+1}^{N}(A^k)^TQ_k\mathbf m_{k-1-j}$ (two numbers; mind the transpose of `Ap[k]`);
   3. the empty plan `u[0..N-1] = 0`, and `return true`.

   At power-up `compareSolvers()` prints the input of your MPC with 60 sweeps next to the LQR input. With the DARE terminal cost and the limit inactive, the converged MPC **is** the LQR (1.3): the two must agree. If they do not, check $H$ and $F$ (until Task 4.2 is done both MPC inputs print 0).
2. **Task 4.2:** `MyMpc::solve()` (the plan array `u[]` stores the deviation inputs $\Delta u_i$):
   1. shift `u[i] = u[i+1]` for $i=0,\dots,N-2$; keep the last value;
   2. $g_i=F_{i0}\Delta\theta+F_{i1}\omega$;
   3. repeat `sweeps` times: for each $i$ in order, $r_i=g_i+\sum_jH_{ij}u_j$, then `u[i] = pendulum_clamp(u[i] - r / H[i][i], -umax, umax)`;
   4. return `u[0]` (the torque, because $u_r=0$).
3. **Task 4.3** (no code): with `MPC_TORQUE_FRACTION = 1.0`, select `2` and read the `compareSolvers()` lines for `MPC_SWEEPS` = 1, 2, 4, 8 and 16: argue for what the trend should be and confirm it.

Start the runs with `USE_SWING_UP 0`, `EQUILIBRIUM 1` and `BALANCE_CONTROLLER 1`. At power-up the sketch prints $G$, $\tau_{\max}$, $u_{\max}$, the LQR $K$ and $P$ of the selected equilibrium and the `compareSolvers()` test; it prints them again after `1` / `2` (when no run is active). Do not continue if `build()` fails or if the 60-sweep input does not match the LQR.

### 3.2 Run A — hanging equilibrium and sign check

1. Select `1` (hanging). Use `MOTOR_VOLTAGE_LIMIT = 1.0` V for the first run.
2. With the pendulum hanging at rest send `s`, move the arm a little by hand and check that the motor pushes it **back** to $\theta=0$. If it pushes away, stop with `x` and check the sensor direction and the sign of your error. Do not continue until the sign is correct.
3. Restore the approved voltage limit, start a new run, give the mass one firm push and let it settle. The MPC adds damping to the lightly damped hanging pole.

![The hanging MPC brings the pendulum back after a strong push.](images/mpc_hanging_push.gif) ![The same, 0.5× slow motion.](images/mpc_hanging_push_slow.gif)\
**A strong push ($-6$ rad/s at 0.5 s) at the hanging equilibrium; the MPC brings the pendulum back (example simulation, left: real time; right: 0.5× slow motion).**

***Optional:** record the peak angle after the push, the recovery time and the peak torque, and save the log as `mpc_hanging.csv`.*

### 3.3 Run B — upright, MPC only (lift by hand)

Select `2` with `USE_SWING_UP 0` (or press `u` until the sketch prints *balance only: lift the pendulum by hand*). Start a run with the pendulum hanging: the motor stays at zero torque. Lift the pendulum slowly by hand towards the top; within `CAPTURE_ANGLE` of the top `pendulum.updateMode()` switches to `BALANCE` and you feel the MPC pull it up. Bring it closer than $\varphi_c=\arcsin(u_{\max}/G)$ (Lab 2) and let go gently.

![Released 0.3 rad from the top, the MPC brings the pendulum upright and holds it.](images/mpc_upright_small_deviation.gif) ![The same, 0.5× slow motion.](images/mpc_upright_small_deviation_slow.gif)\
**Released at rest 0.3 rad from the top, the upright MPC settles in about 0.5 s (example simulation; left: real time, right: 0.5× slow motion).**

Repeat with `BALANCE_CONTROLLER = 3` (the Lab 3 LQR, with the same torque limit) from a similar release, then with `Q_ANGLE = 100` (`BALANCE_CONTROLLER = 1`). Far from the torque limit the MPC and the LQR should agree (1.3); near the limit they differ at most by the solver and constraint effects of 1.2. Compare the speed of the return, the peak torque and the time at the torque limit with the figure below.

![Larger Q_ANGLE gives a faster return and more time at the torque limit.](images/mpc_q_angle_sweep.png)\
**Upright MPC released 0.12 rad from the top with $u_{\max}=0.5\tau_{\max}$: `Q_ANGLE` = 1, 10, 100 (`Q_SPEED` = 0.1, `R_SCALE` = 1). The return time drops from about 0.55 s to 0.23 s as the angle deviation becomes more expensive.**

***Optional:** save the logs as `mpc_upright.csv`, `mpc_lqr.csv` and `mpc_upright_q100.csv`, and record the RMS of the angle deviation $\Delta\theta$ during the last 10 s.*

### 3.4 Run C — torque limit, horizon and sweeps

Set `MPC_TORQUE_FRACTION = 0.3`. This limit can hold the pendulum only within $\varphi_c=\arcsin(u_{\max}/G)\approx0.14$ rad (8°) of the top: with `USE_SWING_UP 1` the swing-up brings the pendulum up slowly enough to be caught; by hand, bring it closer than $\varphi_c$ before you let go. Once it balances, disturb it by about 0.1 rad with a light tap and compare `BALANCE_CONTROLLER = 1` and `3`. Repeat with `MPC_HORIZON` = 1, 3 and 6 and with `MPC_SWEEPS` = 1 and 4. Record the peak torque, the recovery time and the printed longest computation. The figures of 1.3 show what to expect: with the DARE terminal cost the horizon does not change the response, only the computation.

**Mind the computation time.** `BALANCE_CONTROLLER = 2` (60 sweeps) is the converged QP of the figures, but with `MPC_HORIZON = 6` it needs more than 2000 floating-point multiply-adds per solve: longer than the 10 ms period on an Arduino UNO. Read its time in the `compareSolvers()` lines first, and use it on the hardware only with a horizon short enough for that time to be well below 10 ms. The sketch stops the run (`#ABORTED`) if the balance controller ever takes longer than the control period.

![With a tight torque bound, the MPC returns smoothly to the top from a small release.](images/mpc_tight_limit.gif) ![The same, 0.5× slow motion.](images/mpc_tight_limit_slow.gif)\
**Upright MPC with $u_{\max}=0.3\tau_{\max}$, released 0.1 rad from the top (example simulation; the peak torque is 7.38 mN·m and the recovery to within 0.5° takes about 0.4 s).**

![A 2 rad/s kick at 1 s near the top: the MPC re-solves from the measured state at every sample.](images/mpc_disturbance.gif) ![The same, 0.5× slow motion.](images/mpc_disturbance_slow.gif)\
**Disturbance rejection with the upright linear MPC and the full torque limit: a 2 rad/s kick at 1 s (example simulation, left: real time; right: 0.5× slow motion).**

### 3.5 Run D — upright with the swing-up

Press `u` (or set `USE_SWING_UP 1`), select `2`, and start with the pendulum hanging at rest, under the instructor's supervision. The given energy swing-up pumps the pendulum up; the MPC takes over when `pendulum.updateMode()` reports `BALANCE`. Let the run go for its 20 s.

![Energy swing-up followed by MPC balance.](images/mpc_upright_with_swingup.gif) ![The same, 0.5× slow motion.](images/mpc_upright_with_swingup_slow.gif)\
**Energy swing-up + linear MPC (example simulation, 3 V maximum voltage): capture at about 1.28 s, then balance (left: real time; right: 0.5× slow motion).**

Record whether and when the pendulum was captured, whether it stayed up, the peak torque, the RMS upright error, the longest computation and any fall. If it captures and then falls, look at the speed and the saturation at the capture.

At 3 V / 24.6 mN·m limits, do not remove the helper and expect the linear MPC to swing up: the model is local to one equilibrium (1.7). Local stability does not specify a global region of attraction. The optional simulation below isolates the actuator limit: with a stronger actuator the same local linear MPC does reach the top from the bottom.

### 3.6 Optional (simulation only) — linear MPC swing-up with a stronger actuator

**Simulation only. Do not raise `MOTOR_VOLTAGE_LIMIT` above the instructor-approved value on the hardware.** This experiment changes only some simulator's limits; the sketch, the wiring and the hardware procedure stay as in Runs A–D.

![Linear MPC from rest at the bottom, no helper: default limit versus stronger simulated actuators.](images/mpc_swingup_strong_actuator.png)\
**Top: angle deviation to the top; middle: motor torque; bottom: worst deviation in the last 3 s versus the torque limit. With 24.6 mN·m the MPC stops near the tilted equilibrium; from about 41 mN·m it reaches the top. The vertical lines mark the observed threshold (41 mN·m) and $G=53$ mN·m (example simulation, $N=6$, 4 sweeps).**

![Linear MPC only, from the bottom, with a 45 mN·m simulated actuator.](images/mpc_swingup_strong_actuator.gif) ![The same, 0.5× slow motion.](images/mpc_swingup_strong_actuator_slow.gif)\
**Same linear MPC, no helper, 45 mN·m ($0.85\,G$) simulated actuator: it swings up from rest and balances (left: real time; right: 0.5× slow motion). This is not a hardware procedure.**

The point is not that the controller has become global: it is still the same local model and the same cost. The stronger torque makes the saturated plan able to pass the horizontal and reach the capture region, where the upright linearization is accurate.

## 4. Interpretation questions

1. Why is a value function a feedback policy while a stored input sequence is not?
2. Write the MPC problem with $H$ knots and $H-1$ controls. What changes if you add $\Delta\mathbf x_k\in\mathcal X$?
3. Why is the first deviation input of the sketch's MPC equal to $-K\Delta\mathbf x_1$ when the torque constraint is inactive? What happens if you replace $P_H$ by $Q$?
4. Why do the clipped LQR and the constrained MPC almost coincide for this pendulum? Name two ingredients that would make them differ.
5. What is a warm start, and why does it let a few Gauss–Seidel sweeps suffice after each 10 ms sample?
6. If a constant reference were not an equilibrium pair $(\mathbf x_r,\mathbf u_r)$, what term would be missing from the cost?

## Further reading

- K. Chatzilygeroudis, *Applied Optimal Control*, Lecture 5: Model Predictive Control & Nonlinear Trajectory Optimization (`mpc_slides.pdf`).
- J. B. Rawlings, D. Q. Mayne and M. Diehl, *Model Predictive Control: Theory, Computation, and Design*, 2nd ed., Nob Hill Publishing, 2017.
- F. Borrelli, A. Bemporad and M. Morari, *Predictive Control for Linear and Hybrid Systems*, Cambridge University Press, 2017.
- K. J. Åström and R. M. Murray, *Feedback Systems: An Introduction for Scientists and Engineers*, Princeton University Press, 2008 — <https://fbsbook.org/>.
