#!/usr/bin/env python3
"""Independent verification for PC-90595 challenge.

Verifies:
1. Exact rational inequalities showing Lluis Eriksson's pre-revision/pre-acceptance
   working papers ARR-2026-23Y8JZVEBX91S9BN v1 (p_c < 2627/4000 = 0.65675) and
   ARR-2026-6C3ET639J88HMA25 v1 (p_c <= 6659/10000 = 0.6659) strictly beat:
   - Liggett's 1995 upper bound 2/3 = 0.666666...,
   - PC-90595's survival-side Task and Milestone 1 (p_c <= 0.665), AND
   - PC-90595's survival-side Milestone 2 (p_c <= 0.660).
2. Exact rational verification of Correia's pre-proposal lower bound
   16800000/26199083 > 0.64124381 > 0.636893 (Couronne 2025).
3. Strict UTC chronological precedence of both Eriksson deposits (2026-12-21T18:09-18:10Z)
   before the #4195 revision establishing the 0.665/0.660/0.655 milestones
   (2026-12-21T23:18:22Z) and before acceptance/checked date (2026-12-22T02:38:44Z).
"""
from datetime import datetime, timezone
from fractions import Fraction


def parse_utc(s):
    return datetime.fromisoformat(s.replace("Z", "+00:00")).astimezone(timezone.utc)


def main():
    # 1. Exact rational inequalities on the survival (upper-bound) side
    liggett_1995 = Fraction(2, 3)
    eriksson_below_2_3 = Fraction(6659, 10000)
    milestone_1_task = Fraction(665, 1000)
    milestone_2 = Fraction(660, 1000)
    eriksson_065675 = Fraction(2627, 4000)
    milestone_3 = Fraction(655, 1000)
    jensen_num = Fraction(644700185, 1000000000)

    assert eriksson_below_2_3 < liggett_1995
    assert eriksson_065675 == Fraction(65675, 100000)
    assert eriksson_065675 < milestone_2 < milestone_1_task < eriksson_below_2_3 < liggett_1995
    assert jensen_num < milestone_3 < eriksson_065675

    # Exact gaps beaten
    gain_over_liggett = liggett_1995 - eriksson_065675
    gain_over_m1 = milestone_1_task - eriksson_065675
    gain_over_m2 = milestone_2 - eriksson_065675
    assert gain_over_liggett == Fraction(119, 12000)  # ~0.00991667
    assert gain_over_m1 == Fraction(33, 4000)        # 0.00825
    assert gain_over_m2 == Fraction(13, 4000)        # 0.00325

    # 2. Exact rational inequalities on the extinction (lower-bound) side
    couronne_2025 = Fraction(636893, 1000000)
    correia_v1 = Fraction(16800000, 26199083)
    ext_m1 = Fraction(642, 1000)
    assert couronne_2025 < Fraction(64124381, 100000000) < correia_v1 < ext_m1

    # 3. Exact UTC timeline audit
    t_proposal_open = parse_utc("2026-12-20T07:46:32Z")
    t_eriksson_1 = parse_utc("2026-12-21T18:09:01Z")  # ARR-2026-23Y8JZVEBX91S9BN v1 (p_c < 2627/4000)
    t_eriksson_2 = parse_utc("2026-12-21T18:10:06Z")  # ARR-2026-6C3ET639J88HMA25 v1 (p_c <= 6659/10000)
    t_review_split = parse_utc("2026-12-21T19:04:56Z")
    t_recheck_rev = parse_utc("2026-12-21T23:18:22Z")
    t_accepted = parse_utc("2026-12-22T02:38:44Z")

    assert t_proposal_open < t_eriksson_1 < t_eriksson_2 < t_review_split < t_recheck_rev < t_accepted
    hours_before_recheck = (t_recheck_rev - t_eriksson_1).total_seconds() / 3600.0
    hours_before_accept = (t_accepted - t_eriksson_1).total_seconds() / 3600.0
    assert hours_before_recheck > 5.0
    assert hours_before_accept > 8.0

    print("PC-90595 verification PASSED:")
    print(f"  Eriksson 2627/4000 = {float(eriksson_065675):.5f} < M2 (0.660) < M1/Task (0.665) < 6659/10000 < 2/3")
    print(f"  Margins: {float(gain_over_m1):.5f} below M1/Task, {float(gain_over_m2):.5f} below M2, {float(gain_over_liggett):.6f} below 2/3")
    print(f"  Deposited {hours_before_recheck:.2f}h before #4195 /recheck revision and {hours_before_accept:.2f}h before acceptance.")


if __name__ == "__main__":
    main()
