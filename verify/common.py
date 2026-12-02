"""公共构件：布尔原子、宇称向量、低阶边缘矩阵、结果记录。"""
import json
import os
import sys
from itertools import combinations

import numpy as np

# 无论 shell 的代码页如何，stdout 一律按 UTF-8 输出，避免 UnicodeEncodeError
for _s in (sys.stdout, sys.stderr):
    if hasattr(_s, "reconfigure"):
        try:
            _s.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass


def atoms(m):
    """返回 (2^m, m) 的 0/1 原子矩阵，行下标 k 的二进制展开（低位在前）。"""
    return np.array([[(k >> i) & 1 for i in range(m)] for k in range(2 ** m)],
                    dtype=float)


def parity(m):
    """w(z) = (-1)^|z|"""
    z = atoms(m)
    return (-1.0) ** z.sum(axis=1)


def support_matrix(m, r):
    """行 = 所有 |S| <= r 的子集；列 = 原子。S=∅ 行给出总质量。"""
    z = atoms(m)
    rows, labels = [], []
    for k in range(r + 1):
        for S in combinations(range(m), k):
            if len(S) == 0:
                rows.append(np.ones(2 ** m))
            else:
                rows.append(np.prod(z[:, list(S)], axis=1))
            labels.append(S)
    return np.array(rows), labels


def marginals(p, m, r):
    A, labels = support_matrix(m, r)
    return A @ p, A, labels


def fibre_bounds(p0, m):
    """一维纤维 p0 + t w >= 0 的 t 区间。"""
    w = parity(m)
    even = w > 0
    odd = w < 0
    t_lo = -p0[even].min()
    t_hi = p0[odd].min()
    return t_lo, t_hi


class Report:
    """收集 PASS/FAIL 与字符串化的数值，一次性写出 JSON。"""

    def __init__(self, name):
        self.name = name
        self.checks = []
        self.claims = {}
        self.extra = {}

    def check(self, label, ok, detail=""):
        self.checks.append(dict(label=label, pass_=bool(ok), detail=str(detail)))
        print(("[PASS] " if ok else "[FAIL] ") + label + ("  " + str(detail) if detail else ""))
        return ok

    def close(self, label, value, nd=6):
        """把闭式值记录成固定小数位字符串，便于回执里字面匹配。"""
        self.claims[label] = f"{float(value):.{nd}f}"
        print(f"  {label} = {self.claims[label]}")
        return value

    def note(self, key, value):
        self.extra[key] = value

    def write(self, path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        payload = dict(
            script=self.name,
            n_checks=len(self.checks),
            n_failed=sum(1 for c in self.checks if not c["pass_"]),
            checks=self.checks,
            claims=self.claims,
            extra=self.extra,
        )
        with open(path, "w", encoding="utf-8") as f:
            json.dump(payload, f, ensure_ascii=False, indent=2)
        print(f"\n写入 {path}")
        print(f"检查 {len(self.checks)} 项，失败 {payload['n_failed']} 项")
        return payload
