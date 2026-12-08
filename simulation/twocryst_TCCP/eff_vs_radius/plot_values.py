import numpy as np
import matplotlib.pyplot as plt

eff_3_ns, eff_err_3_ns, eff_3_s, eff_err_3_s, bend_angle, radius = np.loadtxt("70mm_xcoll_pencil.csv", delimiter=",", skiprows=1, unpack=True)
beam_eff_3_ns, beam_eff_err_3_ns, beam_eff_3_s, beam_eff_err_3_s, beam_bend_angle, beam_radius = np.loadtxt("70mm_xcoll_beam.csv", delimiter=",", skiprows=1, unpack=True)
o_angle = np.argsort(bend_angle)
o_angle2 = np.argsort(beam_bend_angle)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6), sharey=True)
fig.suptitle("TCCP (70 mm) - XCOLL", fontsize=18)

# ---- Left panel: current plot ----
ax1.errorbar(bend_angle[o_angle], eff_3_ns[o_angle], yerr=eff_err_3_ns[o_angle], fmt="o--", color="royalblue", label="pencil beam")
ax1.errorbar(beam_bend_angle[o_angle2], beam_eff_3_ns[o_angle2], yerr=beam_eff_err_3_ns[o_angle2], fmt="o--", color="green", label="H8 proton beam (not smeared)")
ax1.errorbar(beam_bend_angle[o_angle2], beam_eff_3_s[o_angle2], yerr=beam_eff_err_3_s[o_angle2], fmt="o--", color="darkorange", label="H8 proton beam (smeared)")
ax1.set_title("100% protons", fontsize=14, pad=10, loc="left")
ax1.set_xlabel(r"$\theta_b$ [mrad]", fontsize=14)
ax1.set_ylabel("Channelling efficiency [%]", fontsize=14)
ax1.set_xticks(range(1, 16))
ax1.tick_params(axis='both', labelsize=11)
ax1.grid(alpha=0.3)
ax1.axvline(7, color='black', ls='--', label='original TCCP')
ax1.legend(fontsize=12)

# ---- Right panel: put your new plot here ----
ax2.errorbar(bend_angle[o_angle], eff_3_ns[o_angle], yerr=eff_err_3_ns[o_angle], fmt="o--", color="royalblue", label="pencil beam")
ax2.errorbar(beam_bend_angle[o_angle2], beam_eff_3_ns[o_angle2]-3, yerr=beam_eff_err_3_ns[o_angle2], fmt="o--", color="forestgreen", label="H8 mixed beam (not smeared)")
ax2.errorbar(beam_bend_angle[o_angle2], beam_eff_3_s[o_angle2]-3, yerr=beam_eff_err_3_s[o_angle2], fmt="o--", color="orange", label="H8 mixed beam (smeared)")
ax2.set_title("70% p + 30% π", fontsize=16, pad=10, loc="left")
ax2.set_xlabel(r"$\theta_b$ [mrad]", fontsize=14)
ax2.set_ylabel("Channelling efficiency [%]", fontsize=14)
ax2.set_xticks(range(1, 16))
ax2.tick_params(axis='both', labelsize=11, labelleft=True)
ax2.grid(alpha=0.3)
ax2.axvline(7, color='black', ls='--', label='original TCCP')
ax2.legend(fontsize=12)

# secondary x axis on top: same positions as bend_angle, labelled with the radius
for ax in (ax1, ax2):
    ax_top = ax.twiny()
    ax_top.set_xlim(ax.get_xlim())
    ax_top.set_xticks(bend_angle[o_angle])
    ax_top.set_xticklabels([f"{r:.1f}" for r in radius[o_angle]], fontsize=11)
    ax_top.set_xlabel(r"$R$ [m]", fontsize=14)

plt.tight_layout()
plt.savefig("eff_vs_radius.png", dpi=200)








