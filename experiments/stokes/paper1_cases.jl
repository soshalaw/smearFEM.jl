# Paper 1's squeeze case and slip cases, shared by the probe experiments and single_simulation.jl.

# the cylinder (mm), η, the β = 100 force (kg mm/s²), dt (s) and the start footprint radius a0 (mm) of curved probes
const PAPER1 = (r=25.0, h=40.0, η=100.0, β=100.0, F=9518.61, dt=0.1, a0=10.0)

# Paper 1's six slip cases (4TU ground truth): β and the force that gives each the same squeeze.
const PAPER1_SLIP = [(β=0.01, F=8341.05), (β=10.0, F=9126.09), (β=50.0, F=9371.415),
                     (β=100.0, F=9518.61), (β=500.0, F=9714.87), (β=1000.0, F=9813.0)]

# The force of paper 1's slip case β.
f_ext(β) = only(c.F for c in PAPER1_SLIP if c.β == β)
