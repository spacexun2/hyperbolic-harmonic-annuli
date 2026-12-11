"""Single-threaded numerical widths for the finite disks in Kalaj, sec. 4.2."""

import os

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
import math
import sys

import numpy as np
import scipy
from scipy.integrate import quad, solve_bvp, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


C_N = (24 / 5) * math.sqrt(4 / 3)
OUTER_EPSILON = 1e-8


def solve_energy(degree, radius, cutoff, tolerance, upper):
    """Solve for log H on a truncated disk; use one of two end data."""
    end = radius * (1 - cutoff)
    points = np.unique(np.r_[np.linspace(0, end, 90),
                             radius * (1 - np.geomspace(1, cutoff, 130)), end])
    power = degree - 2
    q = points**power
    eta = (2 * radius / (radius**2 - points**2))**2
    h = np.hypot(1, q) + eta
    derivative = (q * power * points**(power - 1) / np.hypot(1, q)
                  + eta * 4 * points / (radius**2 - points**2)) / h
    end_value = math.log(eta[-1] + (radius**power if upper else 0))

    def ode(r, y):
        return np.vstack((y[1], 2 * (np.exp(y[0]) - r**(2 * power) * np.exp(-y[0]))))

    def jacobian(r, y):
        jac = np.zeros((2, 2, r.size))
        jac[0, 1] = 1
        jac[1, 0] = 2 * (np.exp(y[0]) + r**(2 * power) * np.exp(-y[0]))
        return jac

    solution = solve_bvp(ode, lambda a, b: np.array([a[1], b[0] - end_value]),
                         points, np.vstack((np.log(h), derivative)),
                         S=np.array([[0, 0], [0, -1]]), fun_jac=jacobian,
                         tol=tolerance, max_nodes=18000)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution


def inner_radii(solution, degree, radius, target, angles, tolerance):
    """Develop source rays in the hyperboloid and find their distance-a events."""
    threshold = math.cosh(target)
    result = []
    power = degree - 2
    for angle in angles:
        cosine = math.cos(degree * angle / 2)
        sine = math.sin(degree * angle / 2)

        def ray(r, y):
            root = math.exp(solution.sol(r)[0] / 2)
            other = r**power / root
            u, v = (root + other) * cosine, (root - other) * sine
            p, e, f = y
            return (u * e + v * f, u * p, v * p)

        def crossing(r, y):
            return y[0] - threshold

        crossing.terminal = True
        crossing.direction = 1
        flow = solve_ivp(ray, (0, min(solution.x[-1], radius / 2)), (1, 0, 0),
                         method="DOP853", rtol=tolerance, atol=tolerance / 10,
                         max_step=0.2, events=crossing)
        if not flow.success or len(flow.t_events[0]) != 1:
            raise RuntimeError(f"No inner boundary on ray {angle}")
        result.append(flow.t_events[0][0])
    return np.array(result)


def energies(inner, outer, wedge, grid, angular_grid):
    """Primal and flux-potential energies of continuous bilinear trial functions."""
    dx, dt = 1 / grid, wedge / angular_grid
    columns = angular_grid + 1
    rows = np.arange(grid)[:, None]
    cols = np.arange(angular_grid)[None, :]
    elements = (rows * columns + cols).ravel()
    nodes = elements[:, None] + np.array([0, 1, columns, columns + 1])
    base_x = (rows * dx + 0 * cols).ravel()
    base_t = (0 * rows + cols * dt).ravel()

    def quadrature(order):
        points, weights = np.polynomial.legendre.leggauss(order)
        for x, wx in zip((points + 1) / 2, weights / 2):
            for t, wt in zip((points + 1) / 2, weights / 2):
                theta = base_t + dt * t
                d = outer - inner(theta)
                k = (1 - base_x - dx * x) * inner(theta, 1)
                gx = np.array([t - 1, -t, 1 - t, t]) / dx
                gt = np.array([x - 1, 1 - x, -x, x]) / dt
                yield dx * dt * wx * wt, d, k, gx, gt

    local = np.zeros((len(elements), 4, 4))
    for weight, d, k, gx, gt in quadrature(2):
        grad = gt - (k / d)[:, None] * gx
        local += weight * (np.outer(gx, gx) / d[:, None, None]
                           + d[:, None, None] * grad[:, :, None] * grad[:, None, :])
    stiffness = coo_matrix((local.ravel(), (np.repeat(nodes, 4, axis=1).ravel(),
                                            np.tile(nodes, (1, 4)).ravel()))).tocsr()
    ids = np.arange((grid + 1) * columns)
    primal_fixed = (ids // columns == 0) | (ids // columns == grid)
    dual_fixed = (ids % columns == 0) | (ids % columns == angular_grid)

    def trial(fixed, data):
        values = np.where(fixed, data, 0.0)
        free = np.flatnonzero(~fixed)
        values[free] = spsolve(stiffness[free][:, free], -(stiffness @ values)[free])
        energy = 0.0
        for weight, d, k, gx, gt in quadrature(4):
            # Explicit four-term sums avoid iterative or threaded linear algebra.
            derivative_x = (values[nodes] * gx).sum(axis=1)
            derivative_t = (values[nodes] * gt).sum(axis=1)
            energy += weight * np.sum(derivative_x**2 / d
                                      + d * (derivative_t - k * derivative_x / d)**2)
        return energy

    return trial(primal_fixed, ids // columns == 0), trial(dual_fixed, wedge * (ids % columns != 0))


def experiment(a, b, degree, level):
    if not 0 < a < math.asinh(1 / math.tan(math.pi / degree)):
        raise ValueError("The target inner disk is not strictly in the ideal polygon")
    radius = (b / (2 * C_N))**(2 / degree)
    if radius < 1:
        raise ValueError("The paper's growing-disk bound is used only for T >= 1")
    if b <= 4 * math.atanh(1 - OUTER_EPSILON) + b / C_N:
        raise ValueError("The analytic outer-circle enclosure does not apply")
    cutoff, tol, angles, nx, nt = [(1e-3, 1e-6, 13, 20, 24),
                                   (3e-4, 1e-8, 25, 40, 48),
                                   (1e-4, 2e-10, 49, 80, 96)][level]
    wedge = math.pi / degree
    theta = np.linspace(0, wedge, angles)
    low = solve_energy(degree, radius, cutoff, tol, upper=False)
    high = solve_energy(degree, radius, cutoff, tol, upper=True)
    longer = np.log(inner_radii(low, degree, radius, a, theta, tol / 10))
    shorter = np.log(inner_radii(high, degree, radius, a, theta, tol / 10))
    lower_domain = CubicSpline(theta, longer, bc_type="clamped")
    upper_domain = CubicSpline(theta, shorter, bc_type="clamped")
    midpoints = (theta[:-1] + theta[1:]) / 2
    held_out = midpoints[np.linspace(0, len(midpoints) - 1, 8, dtype=int)]
    off_grid_radii = inner_radii(low, degree, radius, a, held_out, tol / 10)
    off_grid_error = np.max(np.abs(np.log(off_grid_radii) - lower_domain(held_out)))

    def axis_speed(r, sign):
        root = math.exp(low.sol(r)[0] / 2)
        return root + sign * r**(degree - 2) / root

    axis_error = max(abs(quad(axis_speed, 0, math.exp(log_r), args=(sign,),
                              epsabs=2e-10, epsrel=2e-10)[0] - a)
                     for log_r, sign in ((longer[0], 1), (longer[-1], -1)))
    primal, _ = energies(lower_domain, math.log(radius) + math.log1p(-OUTER_EPSILON), wedge, nx, nt)
    _, dual = energies(upper_domain, math.log(radius), wedge, nx, nt)
    return (wedge / primal, dual / wedge, longer, shorter, off_grid_error,
            axis_error, max(len(low.x), len(high.x)),
            max(np.max(low.rms_residuals), np.max(high.rms_residuals)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="run the coarsest grid only")
    args = parser.parse_args()
    cases = [(0.25, b, 3) for b in (64, 256, 1024, 4096)]
    cases += [(0.25, 256, 4), (0.25, 4096, 4)]
    cases += [(0.48, 256, 3), (0.70, 256, 4), (0.70, 1024, 4)]
    print(f"Python {sys.version.split()[0]}; NumPy {np.__version__}; SciPy {scipy.__version__}")
    print(f"C_N={C_N:.12g}; outer epsilon={OUTER_EPSILON:g}")
    wedge = math.pi / 3
    circle = CubicSpline([0, wedge], [-1.25, -1.25], bc_type="clamped")
    primal, dual = energies(circle, 0.75, wedge, 8, 12)
    print(f"Round annulus check (exact width 2): {wedge / primal:.12f}, {dual / wedge:.12f}")
    print("a      b    N  level      width_lo       width_hi     hi-lo  inner_delta  mesh_shift  off_grid   axis_err   nodes   bvp_rms")
    finest = {}
    for a, b, degree in cases:
        previous_inner = None
        for level in range(1 if args.quick else 3):
            lo, hi, longer, shorter, off_grid, axis_error, nodes, residual = experiment(a, b, degree, level)
            if lo > hi:
                raise RuntimeError("The variational width interval is reversed")
            inner_pair = (longer, shorter)
            inner_diff = np.max(np.abs(longer - shorter))
            mesh_shift = ("        -" if previous_inner is None else
                          f"{max(np.max(np.abs(new[::2] - old)) for new, old in zip(inner_pair, previous_inner)):9.2e}")
            previous_inner = inner_pair
            print(f"{a:.2f} {b:5d}  {degree}   {level}     {lo:12.8f}   {hi:12.8f}  "
                  f"{hi-lo:9.2e}  {inner_diff:9.2e}  {mesh_shift}  {off_grid:9.2e}  {axis_error:9.2e}  "
                  f"{nodes:5d}  {residual:9.2e}", flush=True)
        finest[a, b, degree] = lo, hi
    print("Finite differences of width / difference of log b (last mesh):")
    for a, degree, b1, b2 in [(0.25, 3, 64, 256), (0.25, 3, 256, 1024),
                              (0.25, 3, 1024, 4096), (0.25, 3, 256, 4096),
                              (0.25, 4, 256, 4096), (0.70, 4, 256, 1024)]:
        lo1, hi1 = finest[a, b1, degree]
        lo2, hi2 = finest[a, b2, degree]
        scale = math.log(b2 / b1)
        print(f"a={a:.2f} N={degree} b={b1}:{b2}  "
              f"[{(lo2-hi1)/scale:.8f}, {(hi2-lo1)/scale:.8f}]")


if __name__ == "__main__":
    main()
