"""极简两阶段单纯形法（Bland 规则），仅用于本目录的小规模验证。

用法：
    res = linprog_min(c, A_ub=..., b_ub=..., A_eq=..., b_eq=...)
约定：min c'x  s.t.  A_ub x <= b_ub,  A_eq x = b_eq,  x >= 0
返回 dict(status='optimal'|'infeasible'|'unbounded', x, obj)
"""
import numpy as np


def _simplex(T, basis, allowed, tol, max_iter):
    m = T.shape[0] - 1
    for _ in range(max_iter):
        cand = [j for j in allowed if T[m, j] < -tol]
        if not cand:
            return 'optimal'
        j = min(cand)
        col = T[:m, j]
        rhs = T[:m, -1]
        best, best_i = None, -1
        for i in range(m):
            if col[i] > tol:
                r = rhs[i] / col[i]
                if best is None or r < best - 1e-12:
                    best, best_i = r, i
        if best_i < 0:
            return 'unbounded'
        T[best_i] /= T[best_i, j]
        for i in range(m + 1):
            if i != best_i and T[i, j] != 0.0:
                T[i] -= T[i, j] * T[best_i]
        basis[best_i] = j
    return 'max_iter'


def linprog_min(c, A_ub=None, b_ub=None, A_eq=None, b_eq=None,
                tol=1e-9, max_iter=200000):
    c = np.asarray(c, dtype=float).ravel()
    n = c.size
    rows, rhs, is_ub = [], [], []
    if A_ub is not None:
        for r, b in zip(np.atleast_2d(np.asarray(A_ub, float)),
                        np.atleast_1d(np.asarray(b_ub, float))):
            rows.append(r.copy()); rhs.append(float(b)); is_ub.append(True)
    if A_eq is not None:
        for r, b in zip(np.atleast_2d(np.asarray(A_eq, float)),
                        np.atleast_1d(np.asarray(b_eq, float))):
            rows.append(r.copy()); rhs.append(float(b)); is_ub.append(False)
    m = len(rows)
    if m == 0:
        return dict(status='optimal', x=np.zeros(n), obj=0.0)

    A = np.array(rows, float)
    b = np.array(rhs, float)

    n_slack = int(sum(is_ub))
    nv = n + n_slack
    Tab = np.zeros((m, nv))
    Tab[:, :n] = A
    slack_of, k = {}, n
    for i, isu in enumerate(is_ub):
        if isu:
            Tab[i, k] = 1.0
            slack_of[i] = k
            k += 1

    # 把 RHS 归一为非负；翻转后该行的松弛变量变成剩余变量（系数 -1）
    neg = b < 0
    Tab[neg] *= -1.0
    b = np.where(neg, -b, b)

    need_art = [i for i in range(m) if (i not in slack_of) or neg[i]]
    n_art = len(need_art)
    total = nv + n_art
    T = np.zeros((m + 1, total + 1))
    T[:m, :nv] = Tab
    T[:m, -1] = b
    basis = []
    for idx, i in enumerate(need_art):
        T[i, nv + idx] = 1.0
    pos = {i: nv + idx for idx, i in enumerate(need_art)}
    for i in range(m):
        basis.append(pos[i] if i in pos else slack_of[i])

    if n_art > 0:
        c1 = np.zeros(total); c1[nv:] = 1.0
        T[m, :total] = c1 - np.array([c1[bb] for bb in basis]) @ T[:m, :total]
        T[m, -1] = -np.array([c1[bb] for bb in basis]) @ b
        st = _simplex(T, basis, range(total), 1e-9, max_iter)
        if st not in ('optimal', 'unbounded'):
            return dict(status=st, x=None, obj=None)
        if -T[m, -1] > 1e-7:
            return dict(status='infeasible', x=None, obj=None)

    # Phase II
    T[m, :] = 0.0
    T[m, :n] = c
    cb = np.array([c[bb] if bb < n else 0.0 for bb in basis])
    T[m, :total] -= cb @ T[:m, :total]
    T[m, -1] -= cb @ T[:m, -1]
    st = _simplex(T, basis, range(nv), 1e-9, max_iter)
    if st != 'optimal':
        return dict(status=st, x=None, obj=None)

    x = np.zeros(n)
    for i in range(m):
        if basis[i] < n:
            x[basis[i]] = T[i, -1]
    x[np.abs(x) < 1e-12] = 0.0
    return dict(status='optimal', x=x, obj=float(c @ x))


def linprog_max(c, **kw):
    r = linprog_min(-np.asarray(c, float), **kw)
    if r['status'] != 'optimal':
        return r
    return dict(status='optimal', x=r['x'], obj=-r['obj'])


if __name__ == '__main__':
    print('A', linprog_min([1, 1], A_ub=[[-1, -1]], b_ub=[-1]))          # 1
    print('B', linprog_min([1, 2], A_ub=[[1, 1], [-1, 1]], b_ub=[4, 2])['obj'])  # 0
    print('C', linprog_min([-1, -4], A_ub=[[1, 1], [2, 1]], b_ub=[5, 7])['obj'])  # -20
    print('D', linprog_min([1], A_eq=[[1]], b_eq=[2])['obj'])             # 2
    r = linprog_min([1, 1], A_eq=[[1, 1]], b_eq=[1], A_ub=[[1, -1]], b_ub=[-3])
    print('E', r['status'])                                              # infeasible
    print('F', linprog_min([0, 0], A_ub=[[1, 2]], b_ub=[4], A_eq=[[1, -1]], b_eq=[1])['obj'])  # 0
