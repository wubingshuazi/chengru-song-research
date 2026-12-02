"""复核四个合成算例。只依赖 Python 3 标准库，计算使用精确分数。"""

from fractions import Fraction as F


def drop(total_r, r, q0, ql):
    """给定正向流量，计算单漏模型的两端平方压力差。"""
    return q0**2 * r + ql**2 * (total_r - r)


def single_pipe():
    total_r, length = F(1000), F(1000)
    q0, ql, observed_drop = F(1), F("1.2"), F(1264)
    error_q, error_drop = F("0.002"), F(4)
    q0_low, q0_high = q0 - error_q, q0 + error_q
    ql_low, ql_high = ql - error_q, ql + error_q
    drop_low, drop_high = observed_drop - error_drop, observed_drop + error_drop
    assert 0 < q0_low < q0_high < ql_low < ql_high

    nominal = (total_r * ql**2 - observed_drop) / (ql**2 - q0**2)
    assert nominal == 400

    # 两个线性半空间：理论最小压差不大于观测上界，
    # 理论最大压差不小于观测下界。两端流量误差可独立变化。
    lower = (total_r * ql_low**2 - drop_high) / (ql_low**2 - q0_low**2)
    upper = (total_r * ql_high**2 - drop_low) / (ql_high**2 - q0_high**2)
    assert 0 < lower < nominal < upper < total_r
    assert drop(total_r, lower, q0_low, ql_low) == drop_high
    assert drop(total_r, upper, q0_high, ql_high) == drop_low
    x_lower, x_upper = lower * length / total_r, upper * length / total_r

    print(f"单管名义位置：{nominal * length / total_r} m")
    print(f"精确位置区间：[{x_lower}, {x_upper}] m")
    print(f"位置区间小数近似：[{float(x_lower):.6f}, {float(x_upper):.6f}] m")
    print(f"区间宽度：{float(x_upper - x_lower):.6f} m")
    print(f"左端点见证：q0={q0_low}，qL={ql_low}，D={drop_high}")
    print(f"右端点见证：q0={q0_high}，qL={ql_high}，D={drop_low}")


def tree():
    ha, hb, hc = F(8264), F(7125), F(5266)
    qa, qb, qc = F(1), F("0.5"), F("1.7")
    ra, rb, rc = F(1000), F(500), F(600)
    gain = qc - qa - qb
    assert gain == F("0.2")
    print(f"\nY 形管网净流入：{gain}")

    # 每个无漏分支独立给出同一接点的平方压力。
    junction = {
        "A→J": ha - ra * qa**2,
        "B→J": hb - rb * qb**2,
        "J→C": hc + rc * qc**2,
    }
    survivors = []
    for candidate in junction:
        predictions = [value for edge, value in junction.items() if edge != candidate]
        agrees = predictions[0] == predictions[1]
        print(f"候选 {candidate}：其余两支推得 hJ={predictions[0]}、{predictions[1]}，"
              f"{'一致' if agrees else '排除'}")
        if agrees:
            survivors.append((candidate, predictions[0]))

    assert survivors == [("A→J", F(7000))]
    hj = survivors[0][1]
    q_after = qa + gain
    r = (ra * q_after**2 - (ha - hj)) / (q_after**2 - qa**2)
    assert 0 < r < ra and r == 400
    assert q_after + qb == qc
    assert drop(ra, r, qa, q_after) == ha - hj
    print(f"唯一可行位置：A→J 上阻力坐标 r={r}，漏点前后流量 {qa}、{q_after}")


def two_leaks():
    r1, r2 = F(1, 4), F(3, 4)
    total_r, qa, qm, qb = F(1), F(3), F(2), F(1)
    double_drop = qa**2 * r1 + qm**2 * (r2 - r1) + qb**2 * (total_r - r2)
    effective_r = F(7, 16)
    single_drop = drop(total_r, effective_r, qa, qb)
    assert double_drop == single_drop == F(9, 2)
    print(f"\n双漏反例：r={r1}、{r2} 与单漏 r={effective_r} 的端点流量同为 "
          f"{qa}、{qb}，且 D 同为 {single_drop}")


def direction_queries():
    leaves = [format(i, "06b") for i in range(64)]
    # 边由其子节点的路径前缀表示，方向读数回答漏点是否在子树内。
    fixed_cuts = leaves[:-1]
    signatures = {tuple(leaf.startswith(cut) for cut in fixed_cuts) for leaf in leaves}
    assert len(signatures) == len(leaves)
    depths = []
    for leaf in leaves:
        prefix, queries = "", 0
        while len(prefix) < len(leaf):
            cut = prefix + "0"
            prefix += "0" if leaf.startswith(cut) else "1"
            queries += 1
        assert prefix == leaf
        depths.append(queries)
    adaptive = max(depths)
    assert len(fixed_cuts) == len(leaves) - 1 == 63 and adaptive == 6
    assert 2 ** (adaptive - 1) < len(leaves) <= 2**adaptive
    print(f"\n平衡树 64 个候选叶区的二值方向读数：固定切点至少 {len(fixed_cuts)} 次，"
          f"自适应最坏 {adaptive} 次")


if __name__ == "__main__":
    single_pipe()
    tree()
    two_leaks()
    direction_queries()
    print("\n四个合成算例全部通过。")
