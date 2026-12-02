"""用有理数复核同向多漏的逐点定位和多工况不可辨识反例。"""

from fractions import Fraction
from itertools import combinations


LENGTH = 1600
MIN_SPACING = 100
CELL_COUNT = LENGTH // MIN_SPACING
START_HEAD = Fraction(10_000)
START_FLOW = Fraction(1)


def signed_square(flow):
    return flow * abs(flow)


def make_reading(position, leaks):
    """由实际漏点计算测站读数。测站流量取截面右侧值。"""
    previous = Fraction(0)
    head = START_HEAD
    flow = START_FLOW
    for leak_position, outward_leak in leaks:
        if leak_position > position:
            break
        head -= (leak_position - previous) * signed_square(flow)
        flow -= outward_leak
        previous = leak_position
    head -= (position - previous) * signed_square(flow)
    assert head > 0
    return head, flow


def equivalent_leak(left, right, left_reading, right_reading):
    """按两端压流求等效漏位和净外泄量。"""
    left_head, left_flow = left_reading
    right_head, right_flow = right_reading
    left_gradient = signed_square(left_flow)
    right_gradient = signed_square(right_flow)
    offset = (left_head - right_head - (right - left) * right_gradient) / (
        left_gradient - right_gradient
    )
    position = left + offset
    assert left < position <= right
    return position, left_flow - right_flow


def adaptive_bisection(read):
    """只访问质量差非零的区间，并在每个占用的基本区连续定位。"""
    readings = {0: read(0), LENGTH: read(LENGTH)}
    added_stations = []
    recovered = []

    def visit(left, right):
        left_head, left_flow = readings[left]
        right_head, right_flow = readings[right]
        if left_flow == right_flow:
            assert left_head - right_head == (right - left) * signed_square(left_flow)
            return
        if right - left <= MIN_SPACING:
            recovered.append(equivalent_leak(left, right, readings[left], readings[right]))
            return

        midpoint = (left + right) // 2
        assert midpoint % MIN_SPACING == 0 and midpoint not in readings
        readings[midpoint] = read(midpoint)
        added_stations.append(midpoint)
        visit(left, midpoint)
        visit(midpoint, right)

    visit(0, LENGTH)
    return recovered, added_stations


def adaptive_equivalent_position(read_head, read_flow):
    """在等效漏位先读压力，只有确认两侧都有漏时才读流量。"""
    readings = {point: (read_head(point), read_flow(point)) for point in (0, LENGTH)}
    pressure_stations = []
    flow_stations = []
    recovered = []

    def visit(left, right):
        left_head, left_flow = readings[left]
        right_head, right_flow = readings[right]
        if left_flow == right_flow:
            assert left_head - right_head == (right - left) * signed_square(left_flow)
            return

        position, outward_leak = equivalent_leak(left, right, readings[left], readings[right])
        if position == right:
            recovered.append((position, outward_leak))
            return

        assert position not in pressure_stations
        split_head = read_head(position)
        pressure_stations.append(position)
        left_gradient = signed_square(left_flow)
        right_gradient = signed_square(right_flow)
        direction = 1 if right_gradient > left_gradient else -1
        left_residual = direction * (left_head - split_head - (position - left) * left_gradient)
        right_residual = direction * ((right - position) * right_gradient - (split_head - right_head))
        assert left_residual == right_residual >= 0
        if left_residual == 0:
            recovered.append((position, outward_leak))
            return

        split_flow = read_flow(position)
        assert min(left_flow, right_flow) < split_flow < max(left_flow, right_flow)
        flow_stations.append(position)
        readings[position] = (split_head, split_flow)
        visit(left, position)
        visit(position, right)

    visit(0, LENGTH)
    return recovered, pressure_stations, flow_stations


def verify_locations():
    truth = [(150, Fraction(-1, 5)), (650, Fraction(-3, 10)), (1330, Fraction(-2, 5))]
    recovered, added_stations = adaptive_bisection(lambda point: make_reading(point, truth))
    assert recovered == truth
    assert sorted(added_stations) == [100, 200, 400, 600, 700, 800, 1200, 1300, 1400]
    assert make_reading(1600, truth) == (Fraction(66253, 10), Fraction(19, 10))
    fixed_stations = range(0, LENGTH + 1, MIN_SPACING)
    fixed_readings = {point: make_reading(point, truth) for point in fixed_stations}
    fixed_recovered = [
        equivalent_leak(left, right, fixed_readings[left], fixed_readings[right])
        for left, right in zip(fixed_stations, fixed_stations[1:])
        if fixed_readings[left][1] != fixed_readings[right][1]
    ]
    assert fixed_recovered == truth
    equivalent_recovered, pressure_added, flow_added = adaptive_equivalent_position(
        lambda point: make_reading(point, truth)[0],
        lambda point: make_reading(point, truth)[1],
    )
    assert equivalent_recovered == truth
    assert pressure_added == [Fraction(240130, 261), 474, 150, 650, 1330]
    assert flow_added == pressure_added[:2]

    # 等效点恰为一个真实漏点时，读该站右侧流量，漏点归左侧。
    split_at_leak = [(260, Fraction(-1, 2)), (800, Fraction(-1, 2)), (1100, Fraction(-1, 2))]
    split_recovered, split_pressure, split_flow = adaptive_equivalent_position(
        lambda point: make_reading(point, split_at_leak)[0],
        lambda point: make_reading(point, split_at_leak)[1],
    )
    assert split_recovered == split_at_leak
    assert split_pressure.count(800) == 1 and split_pressure[0] == 800
    assert split_flow.count(800) == 1 and split_flow[0] == 800

    # 验证向外泄漏与相距不足 100 m 的情形也适用等效点法。
    outward = [(100, Fraction(1, 10)), (101, Fraction(1, 5)), (102, Fraction(1, 4))]
    outward_recovered, outward_pressure, outward_flow = adaptive_equivalent_position(
        lambda point: make_reading(point, outward)[0],
        lambda point: make_reading(point, outward)[1],
    )
    assert outward_recovered == outward
    assert len(outward_pressure) <= 5 and len(outward_flow) <= 2

    maximum_added = 0
    examined = 0
    for count in range(4):
        for cells in combinations(range(CELL_COUNT), count):
            # 漏点均取各区中心，因此相邻占用区仍满足 100 m 最小间距。
            leaks = [(cell * MIN_SPACING + MIN_SPACING // 2, Fraction(-1, 10)) for cell in cells]
            located, added = adaptive_bisection(lambda point: make_reading(point, leaks))
            assert located == leaks
            equivalent_located, pressure_tested, flow_tested = adaptive_equivalent_position(
                lambda point: make_reading(point, leaks)[0],
                lambda point: make_reading(point, leaks)[1],
            )
            assert equivalent_located == leaks
            assert len(pressure_tested) <= max(0, 2 * count - 1)
            assert len(flow_tested) <= max(0, count - 1)
            maximum_added = max(maximum_added, len(added))
            examined += 1

    assert examined == 697
    assert maximum_added == len(added_stations) == 1 + 2 + 3 + 3 == 9
    print("三处漏位与净外泄量", [(str(position), str(leak)) for position, leak in recovered])
    print("逐点新增测站顺序", added_stations)
    print("逐点总测站", 2 + len(added_stations), "固定总测站", CELL_COUNT + 1)
    print("枚举占用组合", examined, "最大新增测站", maximum_added, "最大总测站", 2 + maximum_added)
    print("等效点法新增测压位置", [str(position) for position in pressure_added])
    print("等效点法新增测流位置", [str(position) for position in flow_added])
    print("等效点法新增压力读数", len(pressure_added), "新增流量读数", len(flow_added))
    print("等效点法总测站", 2 + len(pressure_added))


def verify_registered_positions():
    two_leaks = [(100, Fraction(1, 4)), (700, Fraction(1, 4))]
    left_reading = make_reading(0, two_leaks)
    right_reading = make_reading(LENGTH, two_leaks)
    position, total_leak = equivalent_leak(0, LENGTH, left_reading, right_reading)
    assert (position, total_leak) == (350, Fraction(1, 2))

    first_position, last_position = 100, 700
    left_gradient = signed_square(left_reading[1])
    total_jump = left_gradient - signed_square(right_reading[1])
    first_jump = total_jump * (last_position - position) / (last_position - first_position)
    second_jump = total_jump - first_jump
    assert (first_jump, second_jump) == (Fraction(7, 16), Fraction(5, 16))
    assert left_gradient - first_jump == signed_square(Fraction(3, 4))

    one_leak = [(350, total_leak)]
    assert make_reading(0, one_leak) == left_reading
    assert make_reading(LENGTH, one_leak) == right_reading
    print("登记漏位例", "已知两个候选时跳变权重唯一，允许第三个候选时单双漏端点读数可相同。")


def moments(cumulative_leak, weights):
    assert len(cumulative_leak) == len(weights)
    assert sum(weights) == 1
    return tuple(
        sum(weight * value**degree for value, weight in zip(cumulative_leak, weights))
        for degree in (1, 2)
    )


def verify_multiple_operating_points():
    first = ((0, Fraction(1, 2), 1), (Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)))
    second = ((0, Fraction(2, 5), 1), (Fraction(3, 16), Fraction(25, 48), Fraction(7, 24)))
    first_moments = moments(*first)
    second_moments = moments(*second)
    assert first_moments == second_moments == (Fraction(1, 2), Fraction(3, 8))

    # 当 a>1 时全管流向一致，势压降是 a 的二次多项式。
    # 系数完全相同足以验证所有 a>1，以下代入用于数值复核。
    coefficients = (1, -2 * first_moments[0], first_moments[1])
    assert coefficients == (1, -1, Fraction(3, 8))
    for a in (Fraction(11, 10), Fraction(2), Fraction(9, 2)):
        first_drop = sum(weight * (a - value) ** 2 for value, weight in zip(*first))
        second_drop = sum(weight * (a - value) ** 2 for value, weight in zip(*second))
        assert first_drop == second_drop == a * a - a + Fraction(3, 8)
    print("两个不同漏型的共同矩", tuple(map(str, first_moments)))
    print("对任意 a > 1，共同端流量为 a 与 a-1，共同势压降为 a^2-a+3/8。")


if __name__ == "__main__":
    verify_locations()
    verify_registered_positions()
    verify_multiple_operating_points()
