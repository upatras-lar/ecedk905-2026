# coding: utf-8

import numpy as np
import matplotlib.pyplot as plt
from visualization import visualize_system_states, animate_system

# this function computes the dynamics of the system
def dynamics(x, u):  # state x is a 4x1 vector, input u is a 2x1 vector
    q1, q2 = x[0, 0], x[1, 0]  # the two angles (joints) of the system in rad
    q1_dot, q2_dot = x[2, 0], x[3, 0]  # the two angular velocities in rad/s
    M = np.array([[(m1+m2)*l1**2+m2*l2**2+2*m2*l1*l2*np.cos(q2), m2*l2**2+m2*l1*l2*np.cos(q2)], [m2*l2**2+m2*l1*l2*np.cos(q2), m2*l2**2]])  # the inertia matrix M(q) of the system
    C = np.array([[-2*q2_dot*m2*l1*l2*np.sin(q2), -q2_dot*m2*l1*l2*np.sin(q2)], [q1_dot*m2*l1*l2*np.sin(q2), 0]])  # the Coriolis and centrifugal matrix C(q, q_dot) of the system
    G = np.array([[g*m1*l1*np.sin(q1)+g*m2*(l1*np.sin(q1)+l2*np.sin(q1+q2))], [g*m2*l2*np.sin(q1+q2)]])  # the gravity matrix G(q) of the system
    q_ddot = np.linalg.solve(M, u - C @ np.array([[q1_dot], [q2_dot]]) - G)  # the acceleration q_ddot of the system
    x_dot = np.zeros((4, 1))  # initialize the state derivative x_dot vector
    x_dot[0, 0] = q1_dot
    x_dot[1, 0] = q2_dot
    x_dot[2, 0] = q_ddot[0, 0]
    x_dot[3, 0] = q_ddot[1, 0]
    return x_dot  # return the 4x1 state derivative vector

# runge-kutta 4th order integration
def runge_kutta_4th_order(xk, uk, dt):
    f1 = dynamics(xk, uk)
    f2 = dynamics(xk + f1 * dt / 2., uk)
    f3 = dynamics(xk + f2 * dt / 2., uk)
    f4 = dynamics(xk + f3 * dt, uk)
    x = xk + dt/6. * (f1 + 2.*f2 + 2.*f3 + f4)
    return x

# compute the mechanical energy of the system at a given state
def mechanical_energy_exact(state):
    q1, q2 = state[0, 0], state[1, 0]  # the two angles (joints) of the system in rad
    q1_dot, q2_dot = state[2, 0], state[3, 0]  # the two angular velocities in rad/s
    V = -m1*g*l1*np.cos(q1) - m2*g*(l1*np.cos(q1)+l2*np.cos(q1+q2))  # the potential energy V( of the system
    M = np.array([[(m1+m2)*l1**2+m2*l2**2+2*m2*l1*l2*np.cos(q2), m2*l2**2+m2*l1*l2*np.cos(q2)], [m2*l2**2+m2*l1*l2*np.cos(q2), m2*l2**2]])  # the inertia matrix M(q) of the system
    T = (1/2)*np.array([[q1_dot], [q2_dot]]).T @ M @ np.array([[q1_dot], [q2_dot]])  # the kinetic energy T of the system
    E_mech = V + T  # the mechanical energy of the system
    return E_mech  # return the mechanical energy of the system

# compute the mechanical energy of the system at a given state (approximating the kinetic energy)
def mechanical_energy_approx(states, dt):
    q1s, q2s = np.array([s[0, 0] for s in states]), np.array([s[1, 0] for s in states])  # the two angles at the previous and current state of the system in rad
    V = -m1*g*l1*np.cos(q1s[1]) - m2*g*(l1*np.cos(q1s[1])+l2*np.cos(q1s[0]+q2s[1]))  # the potential energy of the system
    m1_pos_prev = np.array([[l1*np.sin(q1s[0])], [-l1*np.cos(q1s[0])]] )  # the previous position of the mass m1
    m1_pos_current = np.array([[l1*np.sin(q1s[1])], [-l1*np.cos(q1s[1])]] )  # the current position of the mass m1
    m2_pos_prev = np.array([[l1*np.sin(q1s[0]) + l2*np.sin(q1s[0]+q2s[0])], [-l1*np.cos(q1s[0]) - l2*np.cos(q1s[0]+q2s[0])]])  # the previous position of the mass m2
    m2_pos_current = np.array([[l1*np.sin(q1s[1]) + l2*np.sin(q1s[1]+q2s[1])], [-l1*np.cos(q1s[1]) - l2*np.cos(q1s[1]+q2s[1])]])  # the current position of the mass m2    
    v1 = (m1_pos_current - m1_pos_prev) / dt  # the velocity of the mass m1
    v2 = (m2_pos_current - m2_pos_prev) / dt  # the velocity of the mass m2
    T = (1/2)*m1*(v1.T @ v1) + (1/2)*m2*(v2.T @ v2)  # the kinetic energy T of the system
    E_mech = V + T  # the mechanical energy of the system
    return E_mech  # return the mechanical energy of the system

# visualize the mechanical energy of the system during time
def visualize_mechanical_energy(states, dt):
    E_mech_exact = np.zeros((len(states), 1))  # an array to store the exact mechanical energy of the system during time
    E_mech_approx = np.zeros((len(states), 1))  # an array to store the approximated mechanical energy of the system during time
    for k in range(len(states)):
        E_mech_exact[k, 0] = mechanical_energy_exact(states[k])  # compute the mechanical energy of the system at the k-th state
        if k != 0:
            E_mech_approx[k, 0] = mechanical_energy_approx(states[k-1:k+1], dt)  # compute the mechanical energy of the system at the k-th state
        else:
            E_mech_approx[k, 0] = mechanical_energy_exact(states[k])
    fig = plt.figure(figsize = (10, 7))  # the figure object
    fig.suptitle("Visualizing the mechanical energy of the system during time", fontsize = 14)  # the figure's title
    ax_exact = fig.add_subplot(1, 2, 1)  # subplot for the exact mechanical energy
    ax_exact.set_title("Exact mechanical energy", fontsize = 10, fontweight = "bold")
    ax_exact.set_xlabel("t (sec)", fontsize = 10, loc = "right")
    ax_exact.set_ylabel('${E}_{mech}$ (J)', fontsize = 12, loc = "center")
    ax_exact.plot(np.array(range(len(states))) * dt, E_mech_exact, "k-", linewidth = 2)  # plot the exact mechanical energy of the system during time
    ax_approx = fig.add_subplot(1, 2, 2)  # subplot for the approximated mechanical energy
    ax_approx.set_title("Approximated mechanical energy", fontsize = 10, fontweight = "bold")
    ax_approx.set_xlabel("t (sec)", fontsize = 10, loc = "right")
    ax_approx.set_ylabel('${E}_{mech}$ (J)', fontsize = 12, loc = "center")
    ax_approx.plot(np.array(range(len(states))) * dt, E_mech_approx, "k-", linewidth = 2)  # plot the approximated mechanical energy of the system during time
    plt.show()

# test the system's behaviour during time
def run_system(x0, dt, total_time):
    states = [x0]  # list to store the states of the system
    u = np.array([[0.0], [0.0]])  # control input (running the system with zero torque/action)
    for step in range(int(total_time / dt)):
        x = runge_kutta_4th_order(states[-1], u, dt)  # compute the next state of the system
        states.append(x)  # append the next state to the list of states
    return states  # return the states of the system during time

if __name__ == "__main__":
    # visualize the system during time
    global m1, m2, l1, l2, g
    m1, m2 = 1., 1.  # the two masses of the system in kg
    l1, l2 = 0.5, 0.5  # the lengths of the two links of the system in m
    g = 9.81  # gravity's acceleration in m/s^2
    x0 = np.array([[np.pi/2], [0.0], [0.0], [0.0]])  # first initial state
    # x0 = np.array([[np.pi], [-np.pi/2], [5.0], [0.0]])  # second initial state
    total_time = 20.0  # simulation's total time in seconds
    dt = 0.001  # time step of the discrete-time simulation in seconds
    states = run_system(x0, dt, total_time)  # run the simulation
    visualize_mechanical_energy(states, dt)  # visualize the mechanical energy of the system during time    
    visualize_system_states(states, dt)  # visualize the states of the system during time
    animate_system(states, 50, dt, l1, l2)  # animate the movement of the system
