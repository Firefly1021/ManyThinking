"""复算时间半离散圆形平衡解的压力跳跃。仅需 Python 标准库。

单位圆内为正相，初始切向速度为 i*omega*exp(i*theta)。
按原前向更新逐步计算积分面，用式 (3.5)、(3.6) 的投影公式求 X。
其余四个场均为零。脚本检验法向运动、曲率方向和压力跳跃的首阶系数。
"""
from math import log2, pi, sqrt, tanh, cosh, log


def dot(a, b):
    return (a.conjugate() * b).real


def simulate(steps, final_time=0.2, omega=1.0, gamma=1.0, c0=1.0):
    tau = final_time / steps
    z0 = 1.0 + 0.0j
    z_prev = z_old = carrier = z0
    velocity = 1j * omega
    kappa_old = kappa_prev = -1.0
    q0 = sqrt(2.0 * pi * gamma + c0)
    maximum_residual = 0.0
    position_error = 0.0
    determinant_sum = 0.0
    exact_prev = exact_old = z0
    max_jump_error = 0.0
    sum_squares = 0.0
    for k in range(1, steps + 1):
        carrier += tau * velocity
        radius = abs(carrier)
        normal = carrier / radius
        extrapolated = kappa_prev if k == 1 else 2.0 * kappa_prev - kappa_old
        history = z_prev if k == 1 else (4.0 * z_prev - z_old) / 3.0
        z = dot(history, normal) * normal
        if k == 1:
            velocity = (z - z_prev) / tau
            first_increment = z - z0
        else:
            velocity = (3.0 * z - 4.0 * z_prev + z_old) / (2.0 * tau)
            explicit = z_prev + 0.5 * (z_prev - z_old - first_increment) + tau * 1j * omega
            maximum_residual = max(maximum_residual, abs(carrier - explicit))
        kappa = -dot(z, normal) / radius**2
        maximum_residual = max(maximum_residual, abs(dot(velocity, normal)),
                               abs(-z / radius**2 - kappa * normal))
        # 法向速度为零，r 在每层都等于 q0。
        q = sqrt(2.0 * pi * gamma * radius + c0)
        jump = -gamma * q0 * extrapolated / q
        error = gamma - jump
        max_jump_error = max(max_jump_error, abs(error))
        sum_squares += tau * error**2
        exact = 1.0 / cosh(omega * k * tau) + 1j * tanh(omega * k * tau)
        position_error = max(position_error, abs(exact - z))
        if k >= 2:
            w_exact = (exact - exact_prev - 0.5 * (exact_prev - exact_old)
                       + 0.5 * first_increment - tau * 1j * omega)
            determinant_sum += (exact.conjugate() * w_exact).imag
        exact_prev, exact_old = exact, exact_prev
        kappa_prev, kappa_old = kappa, kappa_prev
        z_prev, z_old = z, z_prev
    predicted = gamma * (1.0 + pi * gamma / (2.0 * q0**2)) * omega * tanh(omega * final_time)
    return tau, error, predicted, max_jump_error, sqrt(sum_squares), maximum_residual, position_error, determinant_sum


if __name__ == "__main__":
    print("N       tau         end error      rate    error/tau   expected     L2(time)   max residual   X error   X rate")
    previous = None
    previous_x = None
    for n in (25, 50, 100, 200, 400, 800, 1600, 3200):
        tau, error, predicted, peak, l2_time, residual, xerr, dsum = simulate(n)
        xrate = f"{log2(previous_x / xerr):6.3f}" if previous_x else "   -- "
        rate = f"{log2(abs(previous / error)):6.3f}" if previous else "   -- "
        print(f"{n:4}  {tau:11.4e}  {error:12.6e}  {rate}  {error/tau:10.7f}  "
              f"{predicted:10.7f}  {l2_time:11.4e}  {residual:9.2e}  {xerr:9.3e}  {xrate}")
        assert residual < 1.0e-8
        assert simulate(n, omega=0.0)[3] < 1.0e-12
        previous = error
        previous_x = xerr
    assert abs(error / tau - predicted) < 0.001
    t = 0.2
    expected_sum = (2.0 * log(cosh(t)) + 1.0 / cosh(t) - 1.0) / 4.0
    assert abs(dsum / tau - expected_sum) < 0.0001
    print(f"determinant sum / tau = {dsum/tau:.9f}, predicted = {expected_sum:.9f}")
