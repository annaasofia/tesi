import numpy as np
import matplotlib.pyplot as plt

eff_70_ns, eff_err_70_ns, eff_70_s, eff_err_70_s, bend_angle_70, radius_70 = np.loadtxt("70mm_xcoll_pencil.csv", delimiter=",", skiprows=1, unpack=True)
beam_eff_70_ns, beam_eff_err_70_ns, beam_eff_70_s, beam_eff_err_70_s, beam_bend_angle_70, beam_radius_70 = np.loadtxt("70mm_xcoll_beam.csv", delimiter=",", skiprows=1, unpack=True)
h8_eff_70_ns, h8_eff_err_70_ns, h8_eff_70_s, h8_eff_err_70_s, h8_bend_angle_70, h8_radius_70 = np.loadtxt("70mm_xcoll_h8.csv", delimiter=",", skiprows=1, unpack=True)

eff_74_ns, eff_err_74_ns, eff_74_s, eff_err_74_s, bend_angle_74, radius_74 = np.loadtxt("74mm_xcoll_pencil.csv", delimiter=",", skiprows=1, unpack=True)
beam_eff_74_ns, beam_eff_err_74_ns, beam_eff_74_s, beam_eff_err_74_s, beam_bend_angle_74, beam_radius_74 = np.loadtxt("74mm_xcoll_beam.csv", delimiter=",", skiprows=1, unpack=True)
h8_eff_74_ns, h8_eff_err_74_ns, h8_eff_74_s, h8_eff_err_74_s, h8_bend_angle_74, h8_radius_74 = np.loadtxt("74mm_xcoll_h8.csv", delimiter=",", skiprows=1, unpack=True)

o_angle1 = np.argsort(bend_angle_70)
o_angle2 = np.argsort(beam_bend_angle_70)
o_angle3 = np.argsort(bend_angle_74)
o_angle4 = np.argsort(beam_bend_angle_74)
o_angle5 = np.argsort(h8_bend_angle_70)
o_angle6 = np.argsort(h8_bend_angle_74)

fig = plt.figure(figsize=(16, 12), layout="constrained")
subfig_top, subfig_bot = fig.subfigures(2, 1, hspace=0.05)
ax1, ax2 = subfig_top.subplots(1, 2, sharey=True)
ax3, ax4 = subfig_bot.subplots(1, 2, sharey=True)
subfig_top.suptitle("TCCP (70 mm) - XCOLL", fontsize=18)
subfig_bot.suptitle("TCCP (74 mm) - XCOLL", fontsize=18)

ax1.errorbar(bend_angle_70[o_angle1], eff_70_ns[o_angle1], yerr=eff_err_70_ns[o_angle1], fmt="o--", color="royalblue", label="pencil beam")
ax1.errorbar(beam_bend_angle_70[o_angle2], beam_eff_70_ns[o_angle2], yerr=beam_eff_err_70_ns[o_angle2], fmt="o--", color="darkgreen", label="old H8 beam")
ax1.errorbar(beam_bend_angle_70[o_angle2], beam_eff_70_s[o_angle2], yerr=beam_eff_err_70_s[o_angle2], fmt="o--", color="limegreen", label="old H8 beam (smeared σ=4.5 urad)")
ax1.errorbar(h8_bend_angle_70[o_angle5], h8_eff_70_ns[o_angle5], yerr=h8_eff_err_70_ns[o_angle5], fmt="o--", color="darkorange", label="new H8 beam")
ax1.errorbar(h8_bend_angle_70[o_angle5], h8_eff_70_s[o_angle5], yerr=h8_eff_err_70_s[o_angle5], fmt="o--", color="gold", label="new H8 beam (smeared σ=9.0 urad)")
ax1.set_title("100% protons", fontsize=14, pad=10, loc="left")
ax1.set_xlabel(r"$\theta_b$ [mrad]", fontsize=14)
ax1.set_ylabel("Channelling efficiency [%]", fontsize=14)
ax1.set_xticks(range(1, 16))
ax1.tick_params(axis='both', labelsize=11)
ax1.grid(alpha=0.3)
ax1.axvline(7, color='black', ls='--', label='original bending')
ax1.legend(fontsize=12)

ax2.errorbar(bend_angle_70[o_angle1], eff_70_ns[o_angle1]-3, yerr=eff_err_70_ns[o_angle1], fmt="o--", color="royalblue", label="pencil beam")
ax2.errorbar(beam_bend_angle_70[o_angle2], beam_eff_70_ns[o_angle2]-3, yerr=beam_eff_err_70_ns[o_angle2], fmt="o--", color="darkgreen", label="old H8 beam")
ax2.errorbar(beam_bend_angle_70[o_angle2], beam_eff_70_s[o_angle2]-3, yerr=beam_eff_err_70_s[o_angle2], fmt="o--", color="limegreen", label="old H8 beam (smeared σ=4.5 urad)")
ax2.errorbar(h8_bend_angle_70[o_angle5], h8_eff_70_ns[o_angle5]-3, yerr=h8_eff_err_70_ns[o_angle5], fmt="o--", color="darkorange", label="new H8 beam")
ax2.errorbar(h8_bend_angle_70[o_angle5], h8_eff_70_s[o_angle5]-3, yerr=h8_eff_err_70_s[o_angle5], fmt="o--", color="gold", label="new H8 beam (smeared σ=9.0 urad)")
ax2.set_title("70% p + 30% π", fontsize=16, pad=10, loc="left")
ax2.set_xlabel(r"$\theta_b$ [mrad]", fontsize=14)
ax2.set_ylabel("Channelling efficiency [%]", fontsize=14)
ax2.set_xticks(range(1, 16))
ax2.tick_params(axis='both', labelsize=11, labelleft=True)
ax2.grid(alpha=0.3)
ax2.axvline(7, color='black', ls='--', label='original bending')
ax2.legend(fontsize=12)

ax3.errorbar(bend_angle_74[o_angle3], eff_74_ns[o_angle3], yerr=eff_err_74_ns[o_angle3], fmt="o--", color="royalblue", label="pencil beam")
ax3.errorbar(beam_bend_angle_74[o_angle4], beam_eff_74_ns[o_angle4], yerr=beam_eff_err_74_ns[o_angle4], fmt="o--", color="darkgreen", label="old H8 beam")
ax3.errorbar(beam_bend_angle_74[o_angle4], beam_eff_74_s[o_angle4], yerr=beam_eff_err_74_s[o_angle4], fmt="o--", color="limegreen", label="old H8 beam (smeared σ=4.5 urad)")
ax3.errorbar(h8_bend_angle_74[o_angle6], h8_eff_74_ns[o_angle6], yerr=h8_eff_err_74_ns[o_angle6], fmt="o--", color="darkorange", label="new H8 beam")
ax3.errorbar(h8_bend_angle_74[o_angle6], h8_eff_74_s[o_angle6], yerr=h8_eff_err_74_s[o_angle6], fmt="o--", color="gold", label="new H8 beam (smeared σ=9.0 urad)")
ax3.set_title("100% protons", fontsize=14, pad=10, loc="left")
ax3.set_xlabel(r"$\theta_b$ [mrad]", fontsize=14)
ax3.set_ylabel("Channelling efficiency [%]", fontsize=14)
ax3.set_xticks(range(1, 16))
ax3.tick_params(axis='both', labelsize=11)
ax3.grid(alpha=0.3)
ax3.axvline(6, color='black', ls='--', label='original bending')
ax3.legend(fontsize=12)

ax4.errorbar(bend_angle_74[o_angle4], eff_74_ns[o_angle4]-3, yerr=eff_err_74_ns[o_angle4], fmt="o--", color="royalblue", label="pencil beam")
ax4.errorbar(beam_bend_angle_74[o_angle4], beam_eff_74_ns[o_angle4]-3, yerr=beam_eff_err_74_ns[o_angle4], fmt="o--", color="darkgreen", label="old H8 beam")
ax4.errorbar(beam_bend_angle_74[o_angle4], beam_eff_74_s[o_angle4]-3, yerr=beam_eff_err_74_s[o_angle4], fmt="o--", color="limegreen", label="old H8 beam (smeared σ=4.5 urad)")
ax4.errorbar(h8_bend_angle_74[o_angle6], h8_eff_74_ns[o_angle6]-3, yerr=h8_eff_err_74_ns[o_angle6], fmt="o--", color="darkorange", label="new H8 beam")
ax4.errorbar(h8_bend_angle_74[o_angle6], h8_eff_74_s[o_angle6]-3, yerr=h8_eff_err_74_s[o_angle6], fmt="o--", color="gold", label="new H8 beam (smeared σ=9.0 urad)")
ax4.set_title("70% p + 30% π", fontsize=16, pad=10, loc="left")
ax4.set_xlabel(r"$\theta_b$ [mrad]", fontsize=14)
ax4.set_ylabel("Channelling efficiency [%]", fontsize=14)
ax4.set_xticks(range(1, 16))
ax4.tick_params(axis='both', labelsize=11, labelleft=True)
ax4.grid(alpha=0.3)
ax4.axvline(7, color='black', ls='--', label='original bending')
ax4.legend(fontsize=12)

# secondary x axis on top: same positions as bend_angle, labelled with the radius
for ax, ang, rad in [(ax1, bend_angle_70, radius_70), (ax2, bend_angle_70, radius_70),
                     (ax3, bend_angle_74, radius_74), (ax4, bend_angle_74, radius_74)]:
    o = np.argsort(ang)
    ax_top = ax.twiny()
    ax_top.set_xlim(ax.get_xlim())
    ax_top.set_xticks(ang[o])
    ax_top.set_xticklabels([f"{r:.1f}" for r in rad[o]], fontsize=11)
    ax_top.set_xlabel(r"$R$ [m]", fontsize=14)

plt.savefig("eff_vs_radius.png", dpi=200)


# long crystals comparison: pencil beam vs old H8 beam (smeared σ= urad), 70 mm vs 74 mm
fig2, (ax5, ax6) = plt.subplots(1, 2, figsize=(18, 7), sharey=True, layout="constrained")
fig2.suptitle("Long crystals comparison - XCOLL", fontsize=18)

# (bend_angle, radius, eff, err, order, fmt, color, label, real bending angle [mrad] to highlight, None = no highlight)
series = [
    (bend_angle_70,      radius_70,      eff_70_ns,     eff_err_70_ns,     o_angle1, "o--", "royalblue",      "pencil beam (70 mm)",         7),
    (bend_angle_74,      radius_74,      eff_74_ns,     eff_err_74_ns,     o_angle3, "s--", "navy",           "pencil beam (74 mm)",         6),
    (beam_bend_angle_70, beam_radius_70, beam_eff_70_s, beam_eff_err_70_s, o_angle2, "o--", "darkorange",     "old H8 beam smeared (70 mm)", 7),
    (beam_bend_angle_74, beam_radius_74, beam_eff_74_s, beam_eff_err_74_s, o_angle4, "s--", "firebrick",      "old H8 beam smeared (74 mm)", None),
    (h8_bend_angle_70,   h8_radius_70,   h8_eff_70_s,   h8_eff_err_70_s,   o_angle5, "o--", "mediumseagreen", "new H8 beam smeared (70 mm)", None),
    (h8_bend_angle_74,   h8_radius_74,   h8_eff_74_s,   h8_eff_err_74_s,   o_angle6, "s--", "darkgreen",      "new H8 beam smeared (74 mm)", 6),
]
ring = dict(marker="o", ms=17, mfc="none", mec="black", mew=2, ls="none", zorder=5)
for ang, rad, eff, err, o, fmt, color, lab, real in series:
    ax5.errorbar(ang[o], eff[o], yerr=err[o], fmt=fmt, color=color, label=lab)
    ax6.errorbar(rad[o], eff[o], yerr=err[o], fmt=fmt, color=color, label=lab)
    # highlight the point of the real crystal
    if real is not None:
        k = np.isclose(ang, real)
        ax5.plot(ang[k], eff[k], **ring)
        ax6.plot(rad[k], eff[k], **ring)

ax5.set_title("vs bending angle", fontsize=14, pad=10, loc="left")
ax5.set_xlabel(r"$\theta_b$ [mrad]", fontsize=14)
ax5.set_ylabel("Channelling efficiency [%]", fontsize=14)
ax5.set_xticks(range(1, 16))

ax6.set_title("vs bending radius", fontsize=14, pad=10, loc="left")
ax6.set_xscale("log")
ax6.set_xticks([5, 7, 10, 15, 20, 30, 50, 70])
ax6.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax6.minorticks_off()
ax6.invert_xaxis()   # large R (small bending) on the left, as in ax5
ax6.set_xlabel(r"$R$ [m]", fontsize=14)

for ax in (ax5, ax6):
    ax.tick_params(axis='both', labelsize=11, labelleft=True)
    ax.grid(alpha=0.3)
ax5.plot([], [], **ring, label="real crystals (70 mm: 7 mrad, 74 mm: 6 mrad)")
# legend below the panels: one column per beam (70 mm above 74 mm), real-crystal marker last
h, l = ax5.get_legend_handles_labels()
h, l = h[1:] + h[:1], l[1:] + l[:1]
fig2.legend(h, l, loc="outside lower center", ncol=4, fontsize=12)

fig2.savefig("long_crystals_comparison.png", dpi=200)
