# coding: utf-8

import numpy as np
import matplotlib.pyplot as plt
from qpsolvers import solve_qp
from visualization import visualize_system_states, animate_system

# this function computes the dynamics of the system
def dynamics(x, u):  # state x is a 4x1 vector, input u is a 2x1 vector
    q1, q2 = x[0, 0], x[1, 0]  # the two angles (joints) of the system in rad
    q1_dot, q2_dot = x[2, 0], x[3, 0]  # the two angular velocities in rad/s
    M = np.block([[(m1+m2)*l1**2+m2*l2**2+2*m2*l1*l2*np.cos(q2), m2*l2**2+m2*l1*l2*np.cos(q2)], [m2*l2**2+m2*l1*l2*np.cos(q2), m2*l2**2]])  # the inertia matrix M(q) of the system
    C = np.block([[-2*q2_dot*m2*l1*l2*np.sin(q2), -q2_dot*m2*l1*l2*np.sin(q2)], [q1_dot*m2*l1*l2*np.sin(q2), 0]])  # the Coriolis and centrifugal matrix C(q, q_dot) of the system
    G = np.block([[g*m1*l1*np.sin(q1)+g*m2*(l1*np.sin(q1)+l2*np.sin(q1+q2))], [g*m2*l2*np.sin(q1+q2)]])  # the gravity matrix G(q) of the system
    q_ddot = np.linalg.solve(M, u - C @ np.array([[q1_dot], [q2_dot]]) - G)  # the acceleration q_ddot of the system
    x_dot = np.zeros((4, 1))  # initialize the state derivative x_dot vector
    x_dot[0, 0] = q1_dot
    x_dot[1, 0] = q2_dot
    x_dot[2, 0] = q_ddot[0, 0]
    x_dot[3, 0] = q_ddot[1, 0]
    return x_dot  # return the 4x1 state derivative vector

# this function computes the partial derivative of the dynamics with respect to the state x
def dynamics_dx(x, u):
    dyn_dx = np.zeros((x.shape[0], x.shape[0]))  # initialize the jacobian A to a zero matrix
    q1, q2 = x[0, 0], x[1, 0]  # the two angles (joints) of the system in rad
    q1_dot, q2_dot = x[2, 0], x[3, 0]  # the two angular velocities in rad/s
    x_dot = dynamics(x, u)  # the state derivative x_dot
    q1_ddot, q2_ddot = x_dot[2, 0], x_dot[3, 0]  # the two angular accelerations in rad/s^2
    det_M = m1*m2*l1**2*l2**2+m2**2*l1**2*l2**2*np.sin(q2)**2  # the determinant of matrix M(q)
    M_inv = (1/det_M)*np.array([[m2*l2**2, -m2*l2**2-m2*l1*l2*np.cos(q2)], [-m2*l2**2-m2*l1*l2*np.cos(q2), (m1+m2)*l1**2+m2*l2**2+2.*m2*l1*l2*np.cos(q2)]])  # the inverse of matrix M(q)
    dG_dq = np.array([[g*m1*l1*np.cos(q1)+g*m2*(l1*np.cos(q1)+l2*np.cos(q1+q2)), g*m2*l2*np.cos(q1+q2)], [g*m2*l2*np.cos(q1+q2), g*m2*l2*np.cos(q1+q2)]])  # the partial derivative of G(q) with respect to q
    dCqdot_dq = np.array([[0., -(2.*q1_dot*q2_dot+q2_dot**2)*m2*l1*l2*np.cos(q2)], [0., q1_dot**2*m2*l1*l2*np.cos(q2)]])  # the partial derivative of C(q, q_dot)q_dot with respect to q
    dMqddot_dq = np.array([[0., -(2.*q1_ddot+q2_ddot)*m2*l1*l2*np.sin(q2)], [0., -q1_ddot*m2*l1*l2*np.sin(q2)]])  # the partial derivative of M(q)q_ddot with respect to q
    dCqdot_dqdot = np.array([[-2.*q2_dot*m2*l1*l2*np.sin(q2), -2.*(q1_dot+q2_dot)*m2*l1*l2*np.sin(q2)], [2.*q1_dot*m2*l1*l2*np.sin(q2), 0.]])  # the partial derivative of C(q, q_dot)q_dot with respect to q_dot
    dqddot_dq = -M_inv @ (dCqdot_dq + dG_dq + dMqddot_dq)  # the partial derivative of q_ddot with respect to q
    dqddot_dqdot = -M_inv @ dCqdot_dqdot  # the partial derivative of q_ddot with respect to q_dot
    dyn_dx[:2, 2:] = np.eye(2)
    dyn_dx[2:, :2] = dqddot_dq
    dyn_dx[2:, 2:] = dqddot_dqdot
    return dyn_dx

# this function computes the partial derivative of the dynamics with respect to the input u
def dynamics_du(x, u):
    dyn_du = np.zeros((4, 2))  # initialize the jacobian B to a zero matrix
    q1, q2 = x[0, 0], x[1, 0]  # the two angles (joints) of the system in rad
    det_M = m1*m2*l1**2*l2**2+m2**2*l1**2*l2**2*np.sin(q2)**2  # the determinant of matrix M(q)
    M_inv = (1/det_M)*np.array([[m2*l2**2, -m2*l2**2-m2*l1*l2*np.cos(q2)], [-m2*l2**2-m2*l1*l2*np.cos(q2), (m1+m2)*l1**2+m2*l2**2+2.*m2*l1*l2*np.cos(q2)]])  # the inverse of matrix M(q)
    dyn_du[2:, :] = M_inv  # the last two rows of the jacobian B
    return dyn_du

# this function descritizes the dynamics of the system using the Runge-Kutta 4th order method
def runge_kutta_4th_order(xk, uk, dt):
    f1 = dynamics(xk, uk)
    f2 = dynamics(xk + f1 * dt / 2, uk)
    f3 = dynamics(xk + f2 * dt / 2, uk)
    f4 = dynamics(xk + f3 * dt, uk)
    x = xk + dt / 6 * (f1 + 2*f2 + 2*f3 + f4)
    return x

# linearizing the non linear double pendulum system around the fixed point (x_bar, u_bar)
def linearize(x_bar, u_bar, dt):
    f1 = dynamics(x_bar, u_bar)
    f2 = dynamics(x_bar+dt/2.*f1, u_bar)
    f3 = dynamics(x_bar+dt/2.*f2, u_bar)
    I = np.eye(x_bar.shape[0])
    df1_dx = dynamics_dx(x_bar, u_bar)
    df2_dx = dynamics_dx(x_bar+dt/2.*f1, u_bar) @ (I + dt/2.*df1_dx)
    df3_dx = dynamics_dx(x_bar+dt/2.*f2, u_bar) @ (I + dt/2.*df2_dx)
    df4_dx = dynamics_dx(x_bar+dt*f3, u_bar) @ (I + dt*df3_dx)
    A = I + dt/6.*(df1_dx + 2.*df2_dx + 2.*df3_dx + df4_dx)  # compute the jacobian A
    df1_du = dynamics_du(x_bar, u_bar)
    df2_du = dt/2.*dynamics_dx(x_bar+dt/2.*f1, u_bar) @ df1_du + dynamics_du(x_bar+dt/2.*f1, u_bar)
    df3_du = dt/2.*dynamics_dx(x_bar+dt/2.*f2, u_bar) @ df2_du + dynamics_du(x_bar+dt/2.*f2, u_bar)
    df4_du = dt*dynamics_dx(x_bar+dt*f3, u_bar) @ df3_du + dynamics_du(x_bar+dt*f3, u_bar)
    B = dt/6.*(df1_du + 2.*df2_du + 2.*df3_du + df4_du)  # compute the jacobian B
    return A, B  # return the Jacobians A and B

# evaluate the jacobians A and B of the linearized system using finite differences
def finite_diff_jacobians(x, u, dt, eps = 1e-6):
    K = runge_kutta_4th_order(x, u, dt).shape[0]  # get the size of the multidimensional function f
    N = x.shape[0]  # get the size of the state vector x
    M = u.shape[0]  # get the size of the input vector u
    A, B = np.zeros((K, N)), np.zeros((K, M))  # initialize the jacobians A and B
    for i in range(N):
        dx = np.zeros((N, 1))  # initialize the perturbation vector dx
        dx[i, 0] = eps  # set the i-th element of the perturbation vector dx to eps
        A[:, i:i+1] = (runge_kutta_4th_order(x + dx, u, dt) - runge_kutta_4th_order(x - dx, u, dt)) / (2. * eps)  # compute the i-th column of the jacobian A
    for j in range(M):
        du = np.zeros((M, 1))  # initialize the perturbation vector du
        du[j, 0] = eps  # set the i-th element of the perturbation vector du to eps
        B[:, j:j+1] = (runge_kutta_4th_order(x, u + du, dt) - runge_kutta_4th_order(x, u - du, dt)) / (2. * eps)
    return A, B  # return the jacobians A and B

# solving the LQR control problem using backward Riccati recursion
def lqr(A, B, Q, QN, R):
    K = 100  # the total number of recursion steps
    Pc = [np.zeros((A.shape[1], A.shape[1]))] * K  # initialization of Pc matrices
    Kc = [np.zeros((B.shape[1], A.shape[1]))] * (K-1)  # initialization of Kc matrices
    Pc[K-1] = QN  # set the last P matrix to the terminal cost QN
    for k in range(K-2, -1, -1):  # implementing the backward Riccati recursion
        tmp_1 = (R + B.T @ Pc[k+1] @ B)  # temporary variable to store the matrix R + B.T @ Pc[k+1] @ B
        tmp_2 = B.T @ Pc[k+1] @ A  # temporary variable to store the matrix B.T @ Pc[k+1] @ A
        Kc[k] = np.linalg.solve(tmp_1, tmp_2)  # compute the k-th K matrix
        Pc[k] = Q + A.T @ Pc[k+1] @ (A - B @ Kc[k])  # compute the k-th P matrix
    return Kc[0], Pc[0]  # return the matrices K_inf and P_inf

# evaluate how far from the linearization point the MPC controller is able to control the system
def mpc_controller_range(x_bar, u_bar, control_input_limits, dt, total_time):
    div_parts = 51  # the number of parts to divide the range of the two angles
    q1 = np.linspace(np.pi-0.01, np.pi+0.01, div_parts)  # the range of the first angle q1
    q2 = np.linspace(np.pi-0.01, np.pi+0.01, div_parts)  # the range of the second angle q2
    x1, x2 = np.meshgrid(q1, q2)  # the meshgrid of the two angles
    x1_dot, x2_dot = np.zeros(x1.shape), np.zeros(x2.shape)  # initialize the angular velocities x1_dot and x2_dot
    total_cases = x1.shape[0] * x1.shape[1]  # the total number of cases
    counter = 0  # initialize the counter
    fig = plt.figure(figsize = (10, 7))  # the figure object
    fig.suptitle("MPC controller range", fontsize = 14)  # the figure title
    ax_range = fig.add_subplot(1, 1, 1)  # the 3D axes object
    ax_range.set_xlabel("${q}_1 (rad)$", fontsize = 14, loc = "center")  # the x label
    ax_range.set_ylabel("${q}_2 (rad)$", fontsize = 14, loc = "center")  # the y label
    x0 = x_bar  # the initial state of the system is the fixed point
    for i in range(x1.shape[0]):
        for j in range(x1.shape[1]):
            x_ref = np.array([[x1[i, j]], [x2[i, j]], [x1_dot[i, j]], [x2_dot[i, j]]])  # the reference state, the target state I want to reach
            x = x0  # initialization of state x
            for step in range(int(total_time / dt)):
                u_new = mpc_controller(x, x_bar, u_bar)  # compute the new control input
                # limit the control input to take values in the closed interval defined by two edge points
                u_new = np.minimum(np.maximum(u_new, control_input_limits[0]), control_input_limits[1])
                x = runge_kutta_4th_order(x, u_new, dt)  # compute the next state of the system
            if np.linalg.norm(x - x_ref) < 1e-3:  # if the norm of the difference between the current state and the reference state is less than some acceptable error
                counter += 1  # increase the counter
                ax_range.plot(x1[i, j], x2[i, j], color = "green", marker = ".", markersize = 10)  # plot the x_ref state with green if the LQR controller is able to reach it
            else:
                ax_range.plot(x1[i, j], x2[i, j], color = "red", marker = ".", markersize = 7)  # plot the x_ref state with red if the LQR controller is not able to reach it
    ax_range.set_title("The MPC controller is able to control the system in " + str(counter) + " out of " + str(total_cases) + " cases.", fontsize = 10, fontweight = "bold")
    plt.show()  # show the plot
    pass

def mpc_controller(x, x_bar, u_bar):
    global prev_sol_z
    d[:N] = -A @ (x - x_bar)  # update the d matrix
    # solve the QP problem with warm start using the solve_qp function from the qpsolvers package
    try:
        z = solve_qp(P=H, q=h, A=G, b=d, G=C, h=ulim, solver = "cvxopt", initvals = prev_sol_z).reshape((prev_sol_z.shape[0], -1))  # using one of the solvers ["cvxopt", "osqp"]
    except:
        z = prev_sol_z
    prev_sol_z = z  # store the solution of the QP problem to use it as warm start for the next iteration
    # get only the first input of the solution of the QP problem
    du1 = z[:M].reshape((M, -1))  # get the first du1 input of the solution of the QP problem
    u1 = u_bar + du1  # find the new control input
    return u1  # return the new control input

# test the system's behaviour during time using the control input calculated by the finite horizon MPC controller
def run_system(x0, x_bar, u_bar, control_input_limits, dt, total_time):
    states = [x0]  # list to store the states of the system
    x = x0  # initialization of state x
    # plot the control input u values
    fig = plt.figure(figsize = (10, 7))  # the figure object
    fig.suptitle("Control input u values", fontsize = 14)  # the figure title
    ax_u = fig.add_subplot(1, 1, 1)  # the 3D axes object
    ax_u.set_xlabel("t (sec)", fontsize = 14, loc = "center")  # the x label
    ax_u.set_ylabel("u (Nm)", fontsize = 14, loc = "center")  # the y label
    u_prev = u_bar  # initialize the previous control input
    for step in range(int(total_time / dt)):
        u_new = mpc_controller(x, x_bar, u_bar)  # compute the new control input
        u_new = np.minimum(np.maximum(u_new, control_input_limits[0]), control_input_limits[1])  # enforce the control input limits just to be sure
        x = runge_kutta_4th_order(x, u_new, dt)  # compute the next state of the system
        # x = runge_kutta_4th_order(x, u_new, dt) + np.random.normal(0, 0.01, (x.shape[0], 1))  # compute the next state of the system with some Gaussian noise added to it
        states.append(x)  # append the next state to the list of states
        ax_u.plot([step * dt, (step+1)*dt], [u_prev[0, 0], u_new[0, 0]], "r-")  # plot the control input u1
        ax_u.plot([step * dt, (step+1)*dt], [u_prev[1, 0], u_new[1, 0]], "k-")  # plot the control input u2
        ax_u.legend(["${u}_1$", "${u}_2$"], fontsize = 12, loc = "upper right")  # add a legend to the plot
        u_prev = u_new
    return states  # return the states of the system during time

if __name__ == "__main__":
    global m1, m2, l1, l2, g, prev_sol_z
    m1, m2 = 1., 1.  # the two masses of the system in kg
    l1, l2 = 0.5, 0.5  # the lengths of the two links of the system in m
    g = 9.81  # gravity's acceleration in m/s^2
    x_bar, u_bar = np.array([[np.pi], [0.0], [0.0], [0.0]]), np.array([[0.0], [0.0]])  # the top fixed (stable) point of the system
    x0 = np.array([[0.0], [0.0], [0.0], [0.0]])  # the initial state of the system
    x_ref = np.array([[np.pi], [0.0], [0.0], [0.0]])  # the reference state, the target state I want to reach
    total_time = 10.0  # simulation's total time in seconds
    dt = 0.05  # time step of the discrete-time simulation in seconds

    # linearize the non linear double pendulum system around the fixed point (x_bar, u_bar)
    # A, B = finite_diff_jacobians(x_bar, u_bar, dt)  # compute the jacobians A and B of the linearized system using finite differences
    A, B = linearize(x_bar, u_bar, dt)  # compute the exact jacobians A and B of the linearized system

    # compute the matrices K_inf and P_inf of the infinite horizon LQR controller
    N = A.shape[1]  # the number of states
    M = B.shape[1]  # the number of inputs
    Q = 10.*np.eye(N)  # the states cost of LQR problem
    QN = 10.*np.eye(N)  # the terminal states cost LQR problem
    R = 1.*np.eye(M)  # the inputs cost of LQR problem
    K_inf, P_inf = lqr(A, B, Q, QN, R)  # the infinite horizon matrices K_inf and P_inf of the LQR controller

    # compute the matrices H, h, G, d, C, ulim of the QP problem
    Nh = 20  # the finite horizon of the MPC controller
    H = np.zeros(((Nh-1)*(N+M), (Nh-1)*(N+M)))  # initialize the H matrix
    h = np.zeros(((Nh-1)*(N+M), 1))  # initialize the h matrix
    G = np.zeros(((Nh-1)*N, (Nh-1)*(N+M)))  # initialize the G matrix
    d = np.zeros(((Nh-1)*N, 1))  # initialize the d matrix
    C = np.zeros(((Nh-1)*2*M, (Nh-1)*(N+M)))  # initialize the C matrix
    max_torque = 10.0  # the maximum torque/action I can apply to the system in Nm
    ulim = np.ones(((Nh-1)*2*M, 1)) * max_torque  # the limits of the torque/action I can apply to the system
    prev_sol_z = np.zeros(((Nh-1)*(N+M), 1))
    for k in range(Nh-1):  # fill the matrices H, h, G, d, C, ulim with the appropriate values
        H[k*(N+M):(k*(N+M)+M), k*(N+M):(k*(N+M)+M)] = R
        H[k*(N+M)+M:(k+1)*(N+M), k*(N+M)+M:(k+1)*(N+M)] = Q
        h[k*(N+M)+M:(k+1)*(N+M)] = -Q @ (x_ref - x_bar)
        G[k*N:(k+1)*N, k*(N+M):(k*(N+M)+M)] = B
        G[k*N:(k+1)*N, (k*(N+M)+M):(k+1)*(N+M)] = -np.eye(N)
        if k != 0:
            G[k*N:(k+1)*N, ((k-1)*(N+M)+M):k*(N+M)] = A
        C[2*k*M:(2*k+1)*M, k*(N+M):k*(N+M)+M] = np.eye(M)
        C[(2*k+1)*M:(2*k+2)*M, k*(N+M):k*(N+M)+M] = -np.eye(M)
        ulim[(2*k)*M:(2*k+1)*M] += u_bar
        ulim[(2*k+1)*M:(2*k+2)*M] -= u_bar
        prev_sol_z[(k*(N+M)+M):(k+1)*(N+M)] = x0 - x_bar
    H[-N:, -N:] = P_inf
    h[-N:] = -P_inf @ (x_ref - x_bar)
    d[:N] = -A @ (x0 - x_bar)
    prev_sol_z[-N:] = x0 - x_bar

    # test the system's behaviour during time using the control input calculated by the finite horizon MPC controller
    # mpc_controller_range(x_bar, u_bar, max_torque*np.array([-1, 1]), dt, total_time)  # evaluate how far from the linearization point the MPC controller is able to control the system
    states = run_system(x0, x_bar, u_bar, max_torque*np.array([-1., 1.]), dt, total_time)  # run the simulation using the given data
    visualize_system_states(states, dt)  # visualize the states of the system during time
    animate_system(states, 1, dt, l1, l2)  # animate the movement of the system