from math import sin, cos, pi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

g = 9.81  # acceleration due to gravity (m/s^2)
l1 = 1.0  # length of the first pendulum (m)
l2 = 1.0  # length of the second pendulum (m)
m1 = 1.0  # mass of the first pendulum (kg)
m2 = 1.0  # mass of the second pendulum (kg)

def double_pendulum_derivatives(t,y):
    θ1, θ2, ω1, ω2 = y

    Δ = θ2 - θ1
    den1 = (m1 + m2)*l1 - m2*l1*cos(Δ)**2
    den2 = (l2/l1) * den1

    dθ1 = ω1
    dθ2 = ω2

    dω1 = (m2*l1*ω1**2*sin(Δ)*cos(Δ) +
           m2*g*sin(θ2)*cos(Δ) +
           m2*l2*ω2**2*sin(Δ) -
           (m1 + m2)*g*sin(θ1)) / den1

    dω2 = (-m2*l2*ω2**2*sin(Δ)*cos(Δ) +
           (m1 + m2)*g*sin(θ1)*cos(Δ) -
           (m1 + m2)*l1*ω1**2*sin(Δ) -
           (m1 + m2)*g*sin(θ2)) / den2

    return [dθ1, dθ2, dω1, dω2]

def euler(f, u0, dt, nsteps):
    u = [[0.0] * len(u0) for _ in range(nsteps)]
    u[0] = list(u0)
    for i in range(1, nsteps):
        deriv = f(i * dt, u[i-1])
        u[i] = [u[i-1][j] + dt * deriv[j] for j in range(len(u0))]
    return u

# initial conditions: θ1 = π/2, ω1 = 0, θ2 = π/2, ω2 = 0
u0 = [pi / 2, 0, pi*0.8 , 0]
T = 20.0
dt = 1e-2              
nsteps = int(T/dt)

U = euler(double_pendulum_derivatives, u0, dt, nsteps)

θ1 = [row[0] for row in U]
θ2 = [row[2] for row in U]

# convert to cartesian, ode is in terms of angle
x1 = [l1 * sin(angle) for angle in θ1]
y1 = [-l1 * cos(angle) for angle in θ1]

x2 = [x1[i] + l2 * sin(angle) for i, angle in enumerate(θ2)]
y2 = [y1[i] - l2 * cos(angle) for i, angle in enumerate(θ2)]

# Create a GIF animation with a subset of frames for a manageable file size
step = max(1, len(x1) // 180)
frames = list(range(0, len(x1), step))

fig, ax = plt.subplots(figsize=(6, 6))
ax.set_aspect("equal")
ax.set_xlim(-(l1 + l2) * 1.1, (l1 + l2) * 1.1)
ax.set_ylim(-(l1 + l2) * 1.1, (l1 + l2) * 1.1)
ax.axis("off")

line, = ax.plot([], [], "o-", lw=2, color="tab:blue")
trail, = ax.plot([], [], "-", lw=1, alpha=0.35, color="tab:orange")


def update(frame_idx):
    i = frames[frame_idx]
    line.set_data([0, x1[i], x2[i]], [0, y1[i], y2[i]])
    trail.set_data(x2[:i+1], y2[:i+1])
    return line, trail

ani = FuncAnimation(fig, update, frames=len(frames), interval=20, blit=True)
ani.save("double_pendulum.gif", writer=PillowWriter(fps=30))
plt.close(fig)

