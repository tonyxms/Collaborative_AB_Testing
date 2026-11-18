# Design methods

These five modules implement the Section 5 methods. The main README lists
their roles. Section 4 uses `experiments/section4/frozen_methods/`, which differs
in parameter forwarding and numerical evaluation order.

`P_Z_comp` denotes `I - Z @ inv(Z.T @ Z) @ Z.T`; `Sigma` contains experimental
error standard deviations and `tau` is the subject-effect standard deviation.
`allocation_meth=0` selects SDP and `allocation_meth=1` selects BP. In the greedy
functions, `t_lim` sets the SDP limit; BP uses `integer_program`'s default of
50 seconds. The experiment scripts set solver controls and record status. BP rounding
rules and time limits are specified in each experiment's README.
