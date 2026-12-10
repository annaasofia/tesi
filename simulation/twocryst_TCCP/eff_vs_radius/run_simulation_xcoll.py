import sys
import time
from datetime import datetime
import numpy as np
# import matplotlib as mpl
# import matplotlib.pyplot as plt
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../xcoll_longcrystal'))
import simulation_functions as simfun

import xobjects as xo
import xtrack as xt
import xpart as xp
import xcoll as xc


# Make a context and get a buffer
context = xo.ContextCpu()         # For CPU
# context = xo.ContextCupy()      # For CUDA GPUs
# context = xo.ContextPyopencl()  # For OpenCL GPUs

num_part = int(1e7)
particle_ref = xt.Particles('proton', p0c=180e9)

ANGLE_mrad = sys.argv[1] if len(sys.argv) > 1 else 7
ANGLE = float(ANGLE_mrad)*1e-3

BEAM = sys.argv[2] if len(sys.argv) > 2 else 'pencil'  # 'pencil' or 'beam' or 'h8'

# TCCP
WIDTH = 0.002
HEIGHT = 0.008
LENGTH = 70e-3

# MY CRYST
# WIDTH = 0.002
# HEIGHT = 0.0128
# LENGTH = 74e-3

coll = xc.EverestCrystal(length=LENGTH, material=xc.materials.Silicon, bending_angle=ANGLE,
                         width=WIDTH, height=HEIGHT, side='+', miscut=0., lattice='strip', jaw=-0.001,
                         _context=context)
rng = np.random.default_rng(seed=17)

if BEAM == 'pencil':
    # PENCIL BEAM: tutte le particelle parallele all'asse, posizioni uniformi sulla faccia del cristallo
    x_impact  = rng.uniform(-WIDTH/2, WIDTH/2, num_part)   # larghezza 2 mm, con jaw=-1 mm la faccia va da -1 a +1 mm
    y_impact  = rng.uniform(-HEIGHT/2, HEIGHT/2, num_part)   # altezza 8 mm
    px_impact = np.zeros(num_part)                     # nessuna divergenza
    py_impact = np.zeros(num_part)
elif BEAM == 'beam':
    # H8 ARTICLE BEAM
    sigma_x = 2e-3
    sigma_y = 2e-3
    sigma_px = 60e-6
    sigma_py = 60e-6
    x_impact  = rng.normal(0.0, sigma_x, num_part)
    y_impact  = rng.normal(0.0, sigma_y, num_part)
    px_impact = rng.normal(0.0, sigma_px, num_part)
    py_impact = rng.normal(0.0, sigma_py, num_part)
elif BEAM == 'h8':
    SIGMA_DET = 9e-6
    cov_avg, eigvals, n_list = simfun.cov_matrix(sigma_det_x=SIGMA_DET, sigma_det_y=SIGMA_DET)
    mu_avg = simfun.mean_vector()  # [mu_x, mu_y, mu_px, mu_py]
    rng = np.random.default_rng(seed=82)
    samples = rng.multivariate_normal(mean=mu_avg, cov=cov_avg, size=num_part)
    x_impact  = samples[:, 0]
    y_impact  = samples[:, 1]
    px_impact = samples[:, 2]
    py_impact = samples[:, 3]

part = xp.build_particles(x=x_impact, px=px_impact, y=y_impact, py=py_impact,
                          particle_ref=particle_ref, _context=context)
part_init = part.copy()

print(f"Tracking {num_part} particles (Everest)...     ", end='', flush=True)
start = time.time()
coll.track(part)
print(f"Done in {time.time() - start:.2f} seconds.")

# Sort particles to be able to compare to part_init
part.sort(interleave_lost_particles=True)

outfile = f'{LENGTH*1e3:.0f}mm_xcoll_{BEAM}_{ANGLE_mrad}mrad.npz'

np.savez(outfile,
    # input
    x_in=part_init.x, px_in=part_init.px,
    y_in=part_init.y, py_in=part_init.py,

    # output
    x_out=part.x, px_out=part.px,
    y_out=part.y, py_out=part.py,

    # identifiers
    particle_id_in=part_init.particle_id, particle_id_out=part.particle_id,
    state_in=part_init.state, state_out=part.state,   
    at_element_out=part.at_element, # should tell you where they were lost
    pdg_id_in=part_init.pdg_id, pdg_id_out=part.pdg_id,

    # metadata beam
    bending_angle=7e-3,
    crystal_length=coll.length,
    crystal_x=coll.width,
    crystal_y=coll.height,
    crystal_material='Si',
    p0c=part_init.p0c[0], 
    mass0=part_init.mass0,

    # metadata simulation
    npart=num_part,
    label='cry2',
    # cov_avg=cov_avg,
    # mu_avg=mu_avg,
    # sigma_x = sigma_x,
    # sigma_y = sigma_y,
    # sigma_px = sigma_px,
    # sigma_py = sigma_py,
    angle=ANGLE
)

print(f"Data saved in: {outfile}")