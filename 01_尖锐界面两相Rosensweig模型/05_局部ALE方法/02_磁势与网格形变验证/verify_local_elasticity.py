"""局部 ALE 弹性延拓的二维小网格检验，用 Python 3 和 NumPy 直接运行。

外壁 [0,8]^2，初始内相 [3,5]^2，界面以 (1,0) 平移至 t=1/2。
活动区 (1,7)^2 采用固定单元编号，外侧静止。全域比较时外壁只固定法向。
Lamé 参数均为 1。计算中给定界面速度，只求网格方程。
"""
from itertools import product

import numpy as np


def square_mesh() -> tuple[np.ndarray, np.ndarray]:
    points = list(product(range(9), repeat=2))
    index = {p: k for k, p in enumerate(points)}
    triangles = []
    for x, y in product(range(8), repeat=2):
        a, b, c, d = (index[p] for p in ((x, y), (x+1, y), (x+1, y+1), (x, y+1)))
        triangles.extend(((a, b, c), (a, c, d)))
    return np.array(points, dtype=float), np.array(triangles)


def edges(x: np.ndarray, cells: np.ndarray) -> np.ndarray:
    return x[cells[:, 1:]] - x[cells[:, 0, None]]


def stiffness(x: np.ndarray, cells: np.ndarray) -> np.ndarray:
    """连续 P1 元的 2(Da,Dz)+(div a,div z)，只组装传入的单元。"""
    edge = edges(x, cells)
    det = np.linalg.det(edge)
    assert det.min() > 0
    ref_grad = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    grad = ref_grad @ np.linalg.inv(edge).transpose(0, 2, 1)
    assert np.allclose(np.einsum('tij,tik->tjk', x[cells], grad), np.eye(2))
    h = np.einsum('tip,kq->tikqp', grad, np.eye(2)).reshape(-1, 6, 2, 2)
    strain = (h + h.transpose(0, 1, 3, 2)) * 0.5
    div = np.trace(h, axis1=-2, axis2=-1)
    k = 2*np.einsum('tixy,tjxy->tij', strain, strain) + np.einsum('ti,tj->tij', div, div)
    k *= det[:, None, None] / 2
    dofs = (2*cells[:, :, None] + np.arange(2)).reshape(-1, 6)
    # 为便于逐行比较，在这个小例子里保留全域编号。
    matrix = np.zeros((x.size, x.size))
    np.add.at(matrix, (dofs[:, :, None], dofs[:, None, :]), k)
    return matrix


def velocity(matrix: np.ndarray, free: np.ndarray, prescribed: np.ndarray) -> np.ndarray:
    result = prescribed.ravel().copy()
    rhs = -matrix[free] @ result
    result[free] = np.linalg.solve(matrix[np.ix_(free, free)], rhs)
    assert np.linalg.norm((matrix @ result)[free], ord=np.inf) < 1e-11
    return result.reshape(-1, 2)


def check() -> None:
    ref, cells = square_mesh()
    r = np.max(abs(ref-4), axis=1)
    interface = r == 1
    wall_normal = (ref == 0) | (ref == 8)
    data = np.zeros_like(ref)
    data[interface, 0] = 1.
    local = cells[(r[cells] <= 3).all(axis=1)]
    exterior = r >= 3
    bulk_free = np.flatnonzero(~(wall_normal | interface[:, None]))
    free = np.flatnonzero(np.repeat(~(exterior | interface), 2))
    seam = np.flatnonzero((ref == (1, 4)).all(axis=1))[0]
    a = stiffness(ref, cells)
    b = stiffness(ref, local)
    assert np.allclose(a[free], b[free])
    global_v = velocity(a, bulk_free, data)
    local_v = velocity(b, free, data)
    residual = (a @ local_v.ravel()).reshape(-1, 2)
    assert np.linalg.norm(residual[seam]) > 1
    error = (local_v-global_v).ravel()
    assert np.isclose(local_v.ravel()@a@local_v.ravel() - global_v.ravel()@a@global_v.ravel(),
                      error@a@error)
    print("全域和局部的单元数", len(cells), len(local))
    print("全域和局部的自由度", len(bulk_free), len(free))
    print("(1,4) 处全域速度、局部速度、局部解的全域残差",
          global_v[seam], local_v[seam], residual[seam])
    print("步长  最小参考映射行列式  活动区外相内部节点的最大BDF2速度  全网格最大BDF2速度")
    det0 = np.linalg.det(edges(ref, cells))
    for m in (32, 64, 128, 256, 512, 1024):
        x, old, dt = ref.copy(), None, 1.0/m
        j_min, vmax, vmax_outer = 1., 0., 0.
        for k in range(m//2):
            step_v = velocity(stiffness(x, local), free, data)
            y = x + dt*step_v
            j_min = min(j_min, np.min(np.linalg.det(edges(y, cells)) / det0))
            assert j_min > 0 and np.array_equal(y[exterior], ref[exterior])
            assert np.allclose(y[interface], ref[interface] + [(k+1)*dt, 0])
            if old is not None:
                speed = np.linalg.norm((3*y-4*x+old)/(2*dt), axis=1)
                vmax = max(vmax, speed.max())
                vmax_outer = max(vmax_outer, speed[r == 2].max())
            old, x = x, y
        print(f"1/{m:<5d} {j_min:.9f}          {vmax_outer:.9f}                     {vmax:.9f}")


if __name__ == "__main__":
    check()
