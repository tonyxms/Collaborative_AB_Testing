# Design methods

These five modules implement the Section 5 methods. Their function interfaces,
mathematical expressions, randomization, greedy updates and numerical
stabilization are preserved; unused imports and repeated comments were removed.
The main README describes each module.

`P_Z_comp` denotes `I - Z @ inv(Z.T @ Z) @ Z.T`; `Sigma` contains experimental
error standard deviations and `tau` is the subject-effect standard deviation.
`allocation_meth=0` selects SDP and `allocation_meth=1` selects BP. The optional
`t_lim` argument in the greedy functions is forwarded only to SDP; BP retains
its own 50-second default. Experimental drivers apply their solver thread
settings and check solver status. L2 design construction also applies its
original checked integer rounding.

Section 4 uses the separate computational variant in
`experiments/section4/frozen_methods/`. The versions have the same optimization
formulations but differ in parameter forwarding, objective construction order
and scalar evaluation order. Neither is substituted for the other.
