// Lab 4: linear MPC balance of the pendulum with a torque limit, TORQUE command.   (student sketch: complete the TODOs)
//
// Given: the settings below, the discrete LQR (DiscreteLqr: the DARE of Lab 3, which gives the terminal cost P of the
//        MPC and the LQR baseline), the energy swing-up helper (SwingUp, the Lab 2 law), the solver comparison
//        (compareSolvers()), the prints, the serial keys ('1', '2', 'u', 'h') and the CSV logging.
// Yours (the TODOs, in this order):
//   Task 4.1   MyMpc::build(): the condensed QP, the Hessian H and the gradient matrix F
//   Task 4.2   MyMpc::solve(): warm start, gradient and projected Gauss-Seidel sweeps with the torque limit
//   Task 4.3   no code: check your solver with compareSolvers() and measure its computation time
// Your Pendulum_lar library must have the Lab 2 and Lab 3 TODOs completed (the MPC uses the discretization).
// Enter your own rig-card calibration, mechanical parameters and stored alignment values below.
//
//   theta = 0 : hanging down      theta = pi : upright      (positive theta = positive torque)
//
// The control task is selected at runtime (keys '1' and '2' in the Serial Monitor):
//   EQUILIBRIUM 1  HANGING (stable)   : the pendulum is already down, so there is no swing-up; the MPC holds
//                      it at theta = 0 and rejects disturbances within the torque limit.
//   EQUILIBRIUM 2  UPRIGHT (unstable) : the MPC balances the pendulum at theta = pi. It gets there with
//                      USE_SWING_UP 1 (key 'u'): the energy swing-up (given) pumps it up from the bottom;
//                      USE_SWING_UP 0: the motor stays at zero torque until YOU bring the pendulum by hand
//                      close to the top (pendulum.updateMode() == BALANCE), as in Lab 3.
//
// MPC: on the model linearized at the chosen equilibrium, state x = [theta, omega] and reference
//      x_r = [theta_eq, 0], u_r = 0. The deviation state and input are
//                       dx = [dtheta, omega],  dtheta = wrap(theta - theta_eq),  du = u - u_r = u
//                       dx[k+1] = Ad*dx[k] + Bd*du[k]          (zero-order hold, Ts = control period)
//      At every control period, from the measured deviation dx[0], over N = MPC_HORIZON steps:
//                       min  sum_{k=1..N-1} dx[k]'Q dx[k] + dx[N]'P dx[N] + sum_{k=0..N-1} R du[k]^2
//                       s.t. |du[k]| <= umax
//      with P the DARE solution of Lab 3 as the terminal cost; only du[0] is applied. Eliminating the states
//      (condensing), with U = [du[0] ... du[N-1]]:
//                       min  U'HU + 2 g'U,      g = F*dx[0],      |U| <= umax
//      YOU build H and F (Task 4.1) and solve this QP with a few sweeps of projected Gauss-Seidel, warm-started
//      with the plan of the previous control period (Task 4.2).
//
// Procedure:
//   1. Fill in the calibration results and the pendulum parameters below (Lab 1). Paste the STORED_ lines.
//   2. Let the pendulum hang at rest, open the Serial Monitor (115200) and send 's'. Send 'x' to stop (0 V).
//      Keys: '1'/'2' choose the equilibrium, 'u' the swing-up helper, 'p' pauses the log, 'h' help.
//      At the end of a run the sketch prints the longest balance-controller computation: it must stay well
//      below the control period.
//
// Log (CSV): t_s,theta_rad,omega_rad_s,torque_Nm,voltage_V,mode   (mode 0 = swing-up, 1 = balance)
//
// WARNING: the pendulum moves fast and can hit things. Keep the area clear.

#include <FOC_lar.h>
#include <Pendulum_lar.h>

#define EQUILIBRIUM 1  // initial equilibrium: 1 HANGING (stable), 2 UPRIGHT (switch at runtime)
#define USE_SWING_UP 1 // upright: 1 energy swing-up + MPC, 0 MPC only (lift by hand) (key 'u')

// Motor definitions

#define MOTOR_POLE_PAIRS 7
#define MOTOR_SUPPLY_VOLTAGE 12.0f
#define MOTOR_VOLTAGE_LIMIT 3.0f // limits the torque: max torque = TORQUE_CONSTANT * this
#define SENSOR_ALIGN_VOLTAGE 1.0f

#define STORED_ZERO_ELECTRIC_ANGLE NOT_SET // paste the values printed by motor_AS5600
#define STORED_SENSOR_DIRECTION Direction::UNKNOWN

// Calibration results (Lab 1)

#define TORQUE_CONSTANT NOT_SET // N*m/V    <- REPLACE
#define MOTOR_KE NOT_SET        // V*s/rad  <- REPLACE (low-speed Ke)
#define USE_BACK_EMF_COMP 1     // 1: the torque command includes the back-EMF compensation

// Pendulum parameters (Lab 1)

#define ROD_MASS NOT_SET         // kg   <- REPLACE
#define POINT_MASS NOT_SET       // kg   <- REPLACE
#define PENDULUM_LENGTH NOT_SET  // m    <- REPLACE
#define VISCOUS_FRICTION NOT_SET // N*m*s/rad  <- REPLACE (ring-down)
#define COULOMB_FRICTION NOT_SET // N*m, tau_c  <- REPLACE (ring-down)
#define USE_COULOMB_COMP 1       // 1: add tau_c*sign(omega) to the torque (the MPC model has no Coulomb term)

// Control

#define CONTROL_PERIOD_S 0.01f
#define VELOCITY_ALPHA 0.5f
#define RUN_TIME_S 20.0f // the run stops by itself, then the longest computation is printed

#define CAPTURE_ANGLE 0.4f
#define RELEASE_ANGLE 1.0f

// Energy-based swing-up (given: the same law you implement in Lab 2)
#define SWING_ENERGY_BAND 0.10f  // energy error, as a fraction of E_up, over which the torque ramps to full
#define SWING_ENERGY_RATIO 1.03f // target energy / energy at the top
#define SWING_KICK_SPEED 0.3f    // below this |omega| (rad/s) the last direction is kept

// Cost of the MPC (stage cost) and of the LQR (Lab 3):  R = R_SCALE / max_torque^2
#define Q_ANGLE 10.0f // weight of dtheta^2
#define Q_SPEED 0.1f  // weight of omega^2
#define R_SCALE 1.0f  // larger = gentler torque

// MPC
#define BALANCE_CONTROLLER 1     // 1: your MPC, 2: your MPC with 60 sweeps (converged QP), 3: the LQR (baseline)
                                 // (2 is too slow for an UNO unless the horizon is short: see compareSolvers())
#define MPC_HORIZON 6            // prediction steps N (1 .. MPC_MAX_N)
#define MPC_SWEEPS 4             // projected Gauss-Seidel sweeps per control period
#define MPC_TORQUE_FRACTION 1.0f // the balance torque limit umax is this fraction of the maximum torque (0 < f <= 1)
#define MPC_MAX_N 8              // largest horizon: the size of the arrays of MyMpc (SRAM: 4*(N*N + 3*N) bytes each)

// GIVEN: the discrete LQR of Lab 3. K and P from the discrete algebraic Riccati equation (DARE), iterated as in
// your myLqrGain() of Lab 3. P is the terminal cost of the MPC; K is the LQR baseline (BALANCE_CONTROLLER 3).

struct DiscreteLqr
{
    float K[2];
    float P[2][2];

    bool solve(const float A[2][2], const float B[2], float q_angle, float q_speed, float R)
    {
        float Q[2][2] = {{q_angle, 0.0f}, {0.0f, q_speed}};
        for (int i = 0; i < 2; i++)
        {
            for (int j = 0; j < 2; j++)
            {
                P[i][j] = Q[i][j]; // start with P = Q
            }
        }

        for (int it = 1; it <= 20000; it++)
        {
            float T0 = P[0][0] * B[0] + P[0][1] * B[1]; // T = P*B
            float T1 = P[1][0] * B[0] + P[1][1] * B[1];
            float S = R + B[0] * T0 + B[1] * T1;       // S = R + B'PB
            float L[2] = {A[0][0] * T0 + A[1][0] * T1, // L = A'T = A'PB
                          A[0][1] * T0 + A[1][1] * T1};

            float PA[2][2]; // P*A
            for (int i = 0; i < 2; i++)
            {
                for (int j = 0; j < 2; j++)
                {
                    PA[i][j] = P[i][0] * A[0][j] + P[i][1] * A[1][j];
                }
            }

            float change = 0.0f;
            float size = 0.0f;
            float Pn[2][2]; // Pn = Q + A'PA - L*L'/S
            for (int i = 0; i < 2; i++)
            {
                for (int j = 0; j < 2; j++)
                {
                    Pn[i][j] = Q[i][j] + A[0][i] * PA[0][j] + A[1][i] * PA[1][j] - L[i] * L[j] / S;
                    change = fmaxf(change, fabsf(Pn[i][j] - P[i][j]));
                    size = fmaxf(size, fabsf(Pn[i][j]));
                }
            }
            for (int i = 0; i < 2; i++)
            {
                for (int j = 0; j < 2; j++)
                {
                    P[i][j] = Pn[i][j];
                }
            }

            if (change <= 1e-6f * size) // converged: K = B'PA / S with the final P
            {
                T0 = P[0][0] * B[0] + P[0][1] * B[1];
                T1 = P[1][0] * B[0] + P[1][1] * B[1];
                S = R + B[0] * T0 + B[1] * T1;
                K[0] = (T0 * A[0][0] + T1 * A[1][0]) / S;
                K[1] = (T0 * A[0][1] + T1 * A[1][1]) / S;
                return true;
            }
        }
        return false;
    }

    float torque(float dtheta, float omega) const
    {
        return -(K[0] * dtheta + K[1] * omega);
    }
};

// Condensed linear MPC, solved with projected Gauss-Seidel

struct MyMpc
{
    int N;                         // horizon (number of deviation inputs u[0] .. u[N-1])
    int sweeps;                    // projected Gauss-Seidel sweeps per solve()
    float umax;                    // deviation-input limit |u| <= umax (N*m); u_r = 0
    float H[MPC_MAX_N][MPC_MAX_N]; // Hessian of the condensed QP (symmetric, positive definite)
    float F[MPC_MAX_N][2];         // gradient matrix: g = F * [dtheta, omega]
    float u[MPC_MAX_N];            // the deviation-input plan (warm start of the next solve())

    // Builds H and F for the discrete model (Ad, Bd), the weights Q = diag(q_angle, q_speed) and r, and the
    // terminal cost P. The predicted deviations are dx[k] = Ad^k dx[0] + sum_{j<k} Ad^(k-1-j) Bd du[j], so with
    // m[i] = Ad^i * Bd:
    //   H[i][j] = r*delta_ij + sum_{k=max(i,j)+1..N} m[k-1-i]' Qk m[k-1-j]       Qk = Q (k < N), P (k = N)
    //   F[j]    = sum_{k=j+1..N} (Ad^k)' Qk m[k-1-j]
    // Returns false if the horizon or the number of sweeps is out of range.
    bool build(const float Ad[2][2], const float Bd[2], const float P[2][2], float q_angle, float q_speed, float r,
               int horizon, int n_sweeps, float u_limit)
    {
        if (horizon < 1 || horizon > MPC_MAX_N || n_sweeps < 1)
        {
            return false;
        }
        N = horizon;
        sweeps = n_sweeps;
        umax = u_limit;

        float Q[2][2] = {{q_angle, 0.0f}, {0.0f, q_speed}};

        // given: m[i] = Ad^i * Bd (i = 0 .. N-1) and Ap[k] = Ad^k (k = 0 .. N)
        float m[MPC_MAX_N][2];
        float Ap[MPC_MAX_N + 1][2][2];
        m[0][0] = Bd[0];
        m[0][1] = Bd[1];
        Ap[0][0][0] = 1.0f;
        Ap[0][0][1] = 0.0f;
        Ap[0][1][0] = 0.0f;
        Ap[0][1][1] = 1.0f;
        for (int k = 1; k <= N; k++)
        {
            for (int i = 0; i < 2; i++)
            {
                for (int j = 0; j < 2; j++)
                {
                    Ap[k][i][j] = Ad[i][0] * Ap[k - 1][0][j] + Ad[i][1] * Ap[k - 1][1][j];
                }
            }
            if (k < N)
            {
                m[k][0] = Ad[0][0] * m[k - 1][0] + Ad[0][1] * m[k - 1][1];
                m[k][1] = Ad[1][0] * m[k - 1][0] + Ad[1][1] * m[k - 1][1];
            }
        }

        // TODO (Task 4.1): the condensed QP (handout, section 1.4), from m, Ap, Q, P and r. The indices i, j = 0..N-1
        // are the deviation inputs u[i], u[j]; k = 1..N are the predicted deviations dx[k], weighted by Qk = Q for
        // k < N and by the terminal cost Qk = P for k = N.
        //   1. The Hessian, for i = 0..N-1 and j = i..N-1 (the upper triangle; then max(i, j) + 1 = j + 1):
        //        H[i][j] = (r if i == j, else 0) + sum over k = j+1..N of  m[k-1-i]' * Qk * m[k-1-j]
        //      m[a]' * Qk * m[b] is a number: first the 2-vector v = Qk * m[b], then the dot product of m[a] and v.
        //      H is symmetric: set H[j][i] = H[i][j] too.
        //   2. The gradient matrix, for j = 0..N-1 (row j of F, two numbers):
        //        F[j] = sum over k = j+1..N of  (Ad^k)' * Qk * m[k-1-j]
        //      Mind the transpose: with v = Qk * m[k-1-j], add Ap[k][0][c] * v[0] + Ap[k][1][c] * v[1] to F[j][c]
        //      (c = 0, 1). Start both F[j][0] and F[j][1] at 0.
        //   3. The warm start: u[i] = 0 for i = 0..N-1 (a new problem starts from an empty plan).
        //   4. Return true.
        // Check: compareSolvers() prints the input of your MPC with 60 sweeps; it must equal the LQR input.
        // Remove the next lines when you are done.
        (void)P;
        (void)Q;
        (void)r;
        (void)m;
        (void)Ap;
        return false; // <- replace
    }

    void reset(void)
    {
        for (int i = 0; i < MPC_MAX_N; i++)
        {
            u[i] = 0.0f;
        }
    }

    // Solves  min U'HU + 2 g'U,  |U| <= umax  for the measured deviation and returns u[0] (the torque to apply now).
    float solve(float dtheta, float omega)
    {
        // TODO (Task 4.2): the projected Gauss-Seidel solver (handout, section 1.5). Use the members N, sweeps, umax,
        // H, F and u (the deviation-input plan of the previous call: the warm start).
        //   1. Warm start: shift the previous plan by one step, u[i] = u[i+1] for i = 0..N-2 (u[N-1] stays).
        //   2. The gradient for the measured deviation: g[i] = F[i][0]*dtheta + F[i][1]*omega, for i = 0..N-1
        //      (in a local array float g[MPC_MAX_N]).
        //   3. Repeat `sweeps` times: for i = 0..N-1, in this order,
        //        r = g[i] + sum over j = 0..N-1 of H[i][j]*u[j]
        //        u[i] = pendulum_clamp(u[i] - r / H[i][i], -umax, umax)
        //      Each update is the exact minimum along u[i], inside the limits. The next updates use the new u[i]
        //      at once (Gauss-Seidel).
        //   4. Return u[0] (the torque, because u_r = 0).
        (void)dtheta;
        (void)omega;
        return 0.0f; // <- replace
    }
};

// GIVEN: energy-based swing-up (same law as the Lab 2 implementation)

struct SwingUp
{
    const PendulumModel *model = 0;
    float max_torque = 0.0f;
    float direction = 1.0f; // push direction, kept when the pendulum is almost at rest

    void begin(const PendulumModel &m, float max_torque_nm)
    {
        model = &m;
        max_torque = max_torque_nm;
        direction = 1.0f;
    }

    void reset()
    {
        direction = 1.0f;
    }

    float torque(float theta, float omega)
    {
        if (fabsf(omega) > SWING_KICK_SPEED)
        {
            direction = pendulum_sign(omega);
        }
        float e_up = model->energyUpright();
        float e_error = (SWING_ENERGY_RATIO * e_up - model->energy(theta, omega)) / (SWING_ENERGY_BAND * e_up);
        return pendulum_clamp(e_error, -1.0f, 1.0f) * max_torque * direction;
    }
};

// SimpleFOCMini v1.0 + Arduino UNO: pole pairs, IN1, IN2, IN3, EN
FOC_lar foc(MOTOR_POLE_PAIRS, 11, 10, 9, 8);
Pendulum_lar pendulum; // model, measured state, timing, log, swing-up/balance switching
SwingUp swing;
DiscreteLqr lqr; // terminal cost of the MPC (lqr.P) and the LQR baseline (lqr.K)
MyMpc my_mpc;    // your MPC, MPC_SWEEPS sweeps
MyMpc ref_mpc;   // your MPC with 60 sweeps: the converged QP (BALANCE_CONTROLLER 2 and compareSolvers())

float max_torque = 0.0f;
int equilibrium = EQUILIBRIUM;    // runtime equilibrium: 1 hanging, 2 upright
bool use_swing_up = USE_SWING_UP; // upright: true = energy swing-up + MPC, false = MPC only (lift by hand)
unsigned long max_solve_us = 0;   // longest balance-controller computation of the run
bool run_active = false;          // to print max_solve_us once, when the run ends

// The same test state for all the controllers, each MPC from a cold start (empty plan): the inputs must agree.
// Prints the inputs and the mean time of one solve().
void compareSolvers(void)
{
    const float dtheta = 0.05f;
    const float omega = 0.2f;
    float u_my = 0.0f;
    float u_ref = 0.0f;

    unsigned long t0 = micros();
    for (int i = 0; i < 10; i++)
    {
        my_mpc.reset();
        u_my = my_mpc.solve(dtheta, omega);
    }
    unsigned long t_my = (micros() - t0) / 10;

    t0 = micros();
    for (int i = 0; i < 10; i++)
    {
        ref_mpc.reset();
        u_ref = ref_mpc.solve(dtheta, omega);
    }
    unsigned long t_ref = (micros() - t0) / 10;

    my_mpc.reset();
    ref_mpc.reset();

    Serial.println(F("#test state dtheta = 0.05 rad, omega = 0.2 rad/s, cold start (inputs in mN*m, time of one solve)"));
    Serial.print(F("#  your MPC, "));
    Serial.print(MPC_SWEEPS);
    Serial.print(F(" sweeps : u = "));
    Serial.print(u_my * 1000.0f, 3);
    Serial.print(F("  ("));
    Serial.print(t_my);
    Serial.println(F(" us)"));
    Serial.print(F("#  your MPC, 60 sweeps (converged QP): u = "));
    Serial.print(u_ref * 1000.0f, 3);
    Serial.print(F("  ("));
    Serial.print(t_ref);
    Serial.println(F(" us)"));
    Serial.print(F("#  LQR (no horizon, no limit): u = "));
    Serial.println(lqr.torque(dtheta, omega) * 1000.0f, 3);
}

// Rebuilds the LQR and the two MPCs for the selected equilibrium and prints the check
bool updateControllers(void)
{
    float r_torque = R_SCALE / (max_torque * max_torque);
    float u_limit = MPC_TORQUE_FRACTION * max_torque;

    // the discrete model of the equilibrium (your Lab 3 library functions)
    float Ad[2][2];
    float Bd[2];
    if (equilibrium == 2)
    {
        pendulum.discretizeUpright(CONTROL_PERIOD_S, Ad, Bd);
    }
    else
    {
        pendulum.discretizeAt(0.0f, CONTROL_PERIOD_S, Ad, Bd);
    }

    if (!lqr.solve(Ad, Bd, Q_ANGLE, Q_SPEED, r_torque))
    {
        Serial.println(F("#ERROR: the Riccati iteration did not converge (check the discretization of your library)"));
        return false;
    }
    Serial.print(F("#LQR: K = ["));
    Serial.print(lqr.K[0], 5);
    Serial.print(F(", "));
    Serial.print(lqr.K[1], 5);
    Serial.print(F("]  P = ["));
    Serial.print(lqr.P[0][0], 3);
    Serial.print(F(", "));
    Serial.print(lqr.P[0][1], 3);
    Serial.print(F("; "));
    Serial.print(lqr.P[1][0], 3);
    Serial.print(F(", "));
    Serial.print(lqr.P[1][1], 4);
    Serial.println(F("]"));

    if (!my_mpc.build(Ad, Bd, lqr.P, Q_ANGLE, Q_SPEED, r_torque, MPC_HORIZON, MPC_SWEEPS, u_limit) ||
        !ref_mpc.build(Ad, Bd, lqr.P, Q_ANGLE, Q_SPEED, r_torque, MPC_HORIZON, 60, u_limit))
    {
        Serial.println(F("#ERROR: MyMpc::build() failed (not implemented yet, or MPC_HORIZON not in 1..MPC_MAX_N)"));
        return false;
    }

    // the comparison takes a while on the Arduino: only when no run is active
    if (!pendulum.isRunning())
    {
        compareSolvers();
    }
    return true;
}

void printState(void)
{
    Serial.print(equilibrium == 1 ? F("#equilibrium 1: hanging") : F("#equilibrium 2: upright"));
    if (equilibrium == 2)
    {
        Serial.print(use_swing_up ? F(", swing-up + balance") : F(", balance only: lift the pendulum by hand"));
    }
    Serial.println();
}

void printHelp(void)
{
    Serial.println(F("#Serial commands:"));
    pendulum.printHelp();
    Serial.println(F("1 : equilibrium 1: hanging, the MPC holds theta = 0"));
    Serial.println(F("2 : equilibrium 2: upright, the MPC balances theta = pi"));
    Serial.println(F("u : upright: swing-up helper on / off"));
    Serial.println(F("***"));
}

// Applies the keys read by Pendulum_lar::update()
void handleCommands(void)
{
    char c;
    while ((c = pendulum.readCommand()) != 0)
    {
        switch (c)
        {
        case '1':
        case '2':
            equilibrium = c - '0';
            swing.reset();
            pendulum.resetMode(Pendulum_lar::SWING_UP);
            if (!updateControllers())
            {
                pendulum.stop(); // no valid controller: motor at 0 V
            }
            printState();
            break;

        case 'u':
            use_swing_up = !use_swing_up;
            swing.reset();
            pendulum.resetMode(Pendulum_lar::SWING_UP);
            printState();
            break;

        case 'h':
            printHelp();
            break;

        default:
            break;
        }
    }
}

void setup()
{
    Serial.begin(115200);
    Serial.println();
    Serial.println(F("#Lab 4: linear MPC balance (torque)"));

    // the motor with the stored alignment of Lab 1, and its calibration
    if (!foc.begin(MOTOR_SUPPLY_VOLTAGE, MOTOR_VOLTAGE_LIMIT, SENSOR_ALIGN_VOLTAGE, STORED_ZERO_ELECTRIC_ANGLE,
                   STORED_SENSOR_DIRECTION))
    {
        while (1)
            ;
    }
    foc.setTorqueConstant(TORQUE_CONSTANT);
    foc.setBackEmfConstant(USE_BACK_EMF_COMP ? MOTOR_KE : 0.0f);

    // the pendulum and its model (with the back-EMF compensation off, the motor adds the damping k*Ke)
    pendulum.begin(foc, CONTROL_PERIOD_S, VELOCITY_ALPHA, RUN_TIME_S);
    float b_model = VISCOUS_FRICTION + (USE_BACK_EMF_COMP ? 0.0f : TORQUE_CONSTANT * MOTOR_KE);
    pendulum.setParameters(ROD_MASS, POINT_MASS, PENDULUM_LENGTH, b_model, COULOMB_FRICTION);
    max_torque = foc.getMaxTorque();

    Serial.print(F("#G = "));
    Serial.print(pendulum.gravityTorque() * 1000.0f, 2);
    Serial.print(F(" mN*m, max torque = "));
    Serial.print(max_torque * 1000.0f, 2);
    Serial.print(F(" mN*m, MPC limit umax = "));
    Serial.print(MPC_TORQUE_FRACTION * max_torque * 1000.0f, 2);
    Serial.println(F(" mN*m"));
    Serial.print(F("#MPC: horizon "));
    Serial.print(MPC_HORIZON);
    Serial.print(F(", "));
    Serial.print(MPC_SWEEPS);
    Serial.print(F(" sweeps; balance controller "));
    Serial.println(BALANCE_CONTROLLER);

    pendulum.setCoulombCompensation(USE_COULOMB_COMP != 0);
    pendulum.setCaptureAngles(CAPTURE_ANGLE, RELEASE_ANGLE);
    swing.begin(pendulum, max_torque);

    // the LQR and the MPCs of the initial equilibrium
    if (!updateControllers())
    {
        while (1)
            ;
    }

    printState();
    printHelp();
}

void loop()
{
    foc.update(); // FOC algorithm + apply the last command

    bool control_tick = pendulum.update(); // keys 's', 'x', 'p', timing, and a new sample once per control period
    handleCommands();                      // '1', '2', 'u', 'h'

    if (pendulum.started()) // a new run: reset the controllers
    {
        swing.reset();
        my_mpc.reset();
        ref_mpc.reset();
        pendulum.resetMode(Pendulum_lar::SWING_UP);
        max_solve_us = 0;
        run_active = true;
    }

    if (run_active && !pendulum.isRunning()) // the run has just ended
    {
        Serial.print(F("#longest balance-controller computation = "));
        Serial.print(max_solve_us);
        Serial.println(F(" us"));
        run_active = false;
    }

    if (!control_tick)
    {
        return;
    }

    // the deviation dtheta to the equilibrium
    float dtheta;
    if (equilibrium == 1)
    {
        dtheta = pendulum_wrap_angle(pendulum.theta);
    }
    else
    {
        if (pendulum.updateMode() == Pendulum_lar::SWING_UP)
        {
            // far from the top: the swing-up helper, or zero torque while you lift the pendulum by hand
            pendulum.applyTorque(use_swing_up ? swing.torque(pendulum.theta, pendulum.omega) : 0.0f);
            my_mpc.reset(); // the balance starts from an empty plan at the next capture
            ref_mpc.reset();
            pendulum.log(0);
            return;
        }
        dtheta = pendulum_wrap_angle(pendulum.theta - PENDULUM_LAR_PI);
    }

    // balance: the selected controller, its computation timed
    unsigned long t0 = micros();
    float tau;
    if (BALANCE_CONTROLLER == 1)
    {
        tau = my_mpc.solve(dtheta, pendulum.omega);
    }
    else if (BALANCE_CONTROLLER == 2)
    {
        tau = ref_mpc.solve(dtheta, pendulum.omega);
    }
    else
    {
        tau = lqr.torque(dtheta, pendulum.omega);
    }
    unsigned long elapsed = micros() - t0;
    if (elapsed > max_solve_us)
    {
        max_solve_us = elapsed;
    }
    if (elapsed > (unsigned long)(CONTROL_PERIOD_S * 1e6f)) // too slow: the 10 ms model no longer holds
    {
        pendulum.stop();
        Serial.println(F("#ABORTED: the balance controller took longer than the control period"));
        return;
    }

    // the same torque limit for the three controllers
    float u_limit = MPC_TORQUE_FRACTION * max_torque;
    pendulum.applyTorque(pendulum_clamp(tau, -u_limit, u_limit));
    pendulum.log(1);
}
