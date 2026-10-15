"""Numerical illustration of the positive-epsilon family in Section 5.

This is an exploratory floating-point plot, not a certificate that the chosen
epsilon lies below the nonexplicit threshold in Appendix F.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
EPS = 2e-8
ETA = 1e-6
K = 4 / 5
A, B = 9 / 20, 11 / 20
THETA, WEIGHT = np.polynomial.legendre.leggauss(96)
THETA = (THETA + 1) / 2
WEIGHT = WEIGHT / 2


def tau(u):
    x = np.asarray(u) - 0.5
    return 7 / 12 - x - 200 * x**3


def gamma(u):
    s = tau(u)
    return (2 * s - 1) / (2 * s - 3 * s**2)


def gamma_prime(u):
    x = np.asarray(u) - 0.5
    s = tau(u)
    n = 2 * s - 1
    d = 2 * s - 3 * s**2
    derivative_s = (2 * d - n * (2 - 6 * s)) / d**2
    return derivative_s * (-1 - 600 * x**2)


def root_q(theta, t, z):
    theta, t, z = np.broadcast_arrays(theta, t, z)
    h_theta = z - EPS * theta * z * (1 - z)
    h_t = z - EPS * t * z * (1 - z)
    coeff = gamma(h_theta)
    rhs = (h_theta - h_t) / ETA + t + gamma(h_t) * t**2
    disc = 1 + 4 * coeff * rhs
    if np.any(disc <= 0):
        raise ValueError("The preference-root discriminant is nonpositive")
    return 2 * rhs / (1 + np.sqrt(disc))


def marginal_g(t, z):
    t, z = np.broadcast_arrays(t, z)
    h_t = z - EPS * t * z * (1 - z)
    wt = EPS * z * (1 - z) + ETA * (
        1 + 2 * t * gamma(h_t) - EPS * t**2 * gamma_prime(h_t) * z * (1 - z)
    )
    q = root_q(THETA, t[..., None], z[..., None])
    coeff = gamma(z[..., None] - EPS * THETA * z[..., None] * (1 - z[..., None]))
    interior = (1 - 2 * q + 2 * coeff * q - 3 * coeff * q**2) / (1 + 2 * coeff * q)
    omega = np.where(q <= 0, 1, np.where(q >= 1, 0, interior))
    return wt * np.sum(WEIGHT * omega, axis=-1)


def pointwise_path(t):
    if t <= 1e-12:
        return B
    if t >= 1 - 1e-12:
        return A
    gb = float(marginal_g(t, B))
    ga = float(marginal_g(t, A))
    if gb >= 0:
        return B
    if ga <= 0:
        return A
    return brentq(lambda z: float(marginal_g(t, z)), A, B, xtol=1e-14)


t_grid = np.linspace(0, 1, 1601)
q_grid = np.array([pointwise_path(float(t)) for t in t_grid])
q_interp = PchipInterpolator(t_grid, q_grid)
r_grid = q_grid + K * t_grid
turn = np.diff(np.sign(np.diff(r_grid)))
peaks = np.where(turn < 0)[0] + 1
valleys = np.where(turn > 0)[0] + 1
peaks = peaks[(t_grid[peaks] > 0.45) & (t_grid[peaks] < 0.65)]
valleys = valleys[(t_grid[valleys] > 0.50) & (t_grid[valleys] < 0.75)]
if len(peaks) != 1 or len(valleys) != 1:
    raise RuntimeError(f"Expected one bridge peak and valley, got {peaks}, {valleys}")
t1, t2 = float(t_grid[peaks[0]]), float(t_grid[valleys[0]])
r = lambda t: float(q_interp(t) + K * t)
c_lo, c_hi = r(t2), r(t1)
quad_x, quad_w = np.polynomial.legendre.leggauss(192)


def contacts(c):
    alpha = brentq(lambda t: r(t) - c, 0, t1, xtol=1e-13)
    beta = brentq(lambda t: r(t) - c, t2, 1, xtol=1e-13)
    return alpha, beta


def bridge_balance(c):
    alpha, beta = contacts(c)
    t = (beta - alpha) * (quad_x + 1) / 2 + alpha
    z = c - K * t
    return float((beta - alpha) / 2 * np.dot(quad_w, marginal_g(t, z)))


f_lo, f_hi = bridge_balance(c_lo), bridge_balance(c_hi)
if not f_lo > 0 > f_hi:
    raise RuntimeError(f"Unexpected bridge endpoint signs: {f_lo}, {f_hi}")
c_star = brentq(bridge_balance, c_lo, c_hi, xtol=1e-13)
alpha, beta = contacts(c_star)


def optimal_path(t):
    t = np.asarray(t)
    return np.where((t >= alpha) & (t <= beta), c_star - K * t, q_interp(t))


h_grid = optimal_path(t_grid)
max_rise_index = int(np.argmax(np.diff(h_grid)))
print("max path rise", float(np.diff(h_grid)[max_rise_index]), "near", float(t_grid[max_rise_index]))
if not np.all(np.diff(h_grid) <= 1e-8):
    raise RuntimeError("The plotted path is not decreasing")

# Equal coordinates on both type axes, with extra resolution on the slope.
# Include these coordinates among trial ranks so the diagonal identity is
# represented directly, rather than reconstructed across unequal grids.
type_grid = np.unique(np.round(np.r_[np.linspace(0,1,81),
                            np.linspace(.48,.68,161),alpha,beta],14))
rank_grid = np.unique(np.round(np.r_[np.linspace(0,1,1801),type_grid],14))
rank_heights = optimal_path(rank_grid)
surface = np.empty((len(type_grid), len(type_grid)))
min_rank_slope = np.inf
for j, theta in enumerate(type_grid):
    preference_at_rank = root_q(theta, rank_grid, rank_heights)
    min_rank_slope = min(min_rank_slope, float(np.min(np.diff(preference_at_rank) / np.diff(rank_grid))))
    if np.any(np.diff(preference_at_rank) <= 0):
        raise RuntimeError("Sampled preference-root map is not increasing")
    assigned_rank = np.interp(type_grid, preference_at_rank, rank_grid)
    surface[:, j] = optimal_path(assigned_rank)

if min_rank_slope < 0.25:
    raise RuntimeError("Sampled rank margin misses the model's sigma")

diagonal_error = float(np.max(np.abs(np.diag(surface)-optimal_path(type_grid))))
if diagonal_error > 1e-10:
    raise RuntimeError(f"The surface misses d(t,t)=h(t): {diagonal_error}")

# The preview uses the same data and normalized positions as the MATLAB figure.
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FormatStrFormatter
from scipy.io import savemat

c_grid = np.linspace(c_lo, c_hi, 121)
f_grid = np.array([bridge_balance(float(c)) for c in c_grid])
bridge_t = np.linspace(alpha, beta, 401)

D = dict(
    tGrid=t_grid, qGrid=q_grid, hGrid=h_grid,
    bridgeT=bridge_t, cGrid=c_grid, fGrid=f_grid,
    schemaVersion=2, thetaGrid=type_grid, phiGrid=type_grid,
    deductibleSurface=surface, diagonalT=t_grid, diagonalH=h_grid,
    diagonalError=diagonal_error,
    cStar=c_star, alpha=alpha, beta=beta, cLo=c_lo, cHi=c_hi,
    eps=EPS, eta=ETA, K=K, a=A, b=B,
    rankSlopeMin=min_rank_slope,
)
savemat(HERE / "family-figure-data.mat", {"D": D}, do_compression=True)

NAVY = "#16354c"
COPPER = "#ca704a"
TEAL = "#3f8d91"
SLATE = "#81919e"
MUTED = "#637583"
GRID = "#e4e9eb"
PALE_ORANGE = "#f5e5db"
PALE_TEAL = "#e5f0ef"
WHITE = "#ffffff"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
    "font.size": 11,
    "mathtext.fontset": "dejavusans",
    "axes.labelsize": 11,
    "axes.labelcolor": NAVY,
    "axes.edgecolor": "#a8b5bf",
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.labelsize": 10, "ytick.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.facecolor": WHITE,
})
fig = plt.figure(figsize=(17, 7.6), facecolor=WHITE)
fig.text(.060, .940, "A maximum-rate bridge in deductible insurance",
         fontsize=22, color=NAVY, weight="bold", va="center")
fig.text(.060, .890,
         "From rank-by-rank choices to a menu for two-dimensional buyer types",
         fontsize=12, color=MUTED, va="center")
fig.text(.945, .937, "NUMERICAL ILLUSTRATION",
         fontsize=8.5, color=MUTED, ha="right", va="center")
fig.add_artist(plt.Line2D([.060, .945], [.853, .853],
                        transform=fig.transFigure, color=GRID, lw=1))

def panel_title(x, title, subtitle):
    fig.text(x, .804, title, fontsize=13.5, color=NAVY, weight="bold")
    fig.text(x, .770, subtitle, fontsize=10.5, color=MUTED)

def style(ax, grid=True):
    ax.set_facecolor(WHITE)
    ax.tick_params(direction="out", length=3.5, width=.7, pad=5)
    ax.spines["left"].set_linewidth(.7)
    ax.spines["bottom"].set_linewidth(.7)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(axis="y", color=GRID, linewidth=.65)

surface_cmap=LinearSegmentedColormap.from_list(
    "deductible_surface",[NAVY,"#2e6e84","#75aaa9","#d0e2dc","#f7f4e9"],256)

def draw_surface(ax, fontsize=10):
    theta_mesh, phi_mesh = np.meshgrid(type_grid,type_grid)
    ax.set_proj_type("ortho")
    # Look across the diagonal, rather than along it: its changing height
    # should remain visible in projection.
    ax.view_init(elev=26,azim=-45)
    # A square type domain, with the vertical scale explicitly labeled.
    ax.set_box_aspect((1,1,.60))
    ax.plot([0,1],[0,1],[.435,.435],color=SLATE,
            linestyle=(0,(3,4)),linewidth=1,zorder=0)
    plotted=ax.plot_surface(theta_mesh,phi_mesh,surface,cmap=surface_cmap,
                 vmin=A,vmax=B,rcount=len(type_grid),ccount=len(type_grid),
                 linewidth=0,antialiased=False,shade=False,
                 rasterized=True,zorder=1)
    ax.plot_wireframe(theta_mesh,phi_mesh,surface,rstride=18,cstride=20,
                     color="#97b3b6",linewidth=.35,alpha=.38,zorder=2)
    # These coordinates lie on the actual surface; no artificial height offset.
    ax.plot(t_grid,t_grid,h_grid,color=WHITE,lw=5.2,zorder=4)
    ax.plot(t_grid,t_grid,h_grid,color=COPPER,lw=2.8,zorder=5)
    ax.plot(bridge_t,bridge_t,optimal_path(bridge_t),color=COPPER,lw=4,zorder=6)
    for contact in (alpha,beta):
        ax.scatter(contact,contact,optimal_path(contact),
                   s=34,color=COPPER,edgecolor=WHITE,linewidth=.9,depthshade=False,zorder=7)
    ax.set(xlim=(0,1),ylim=(0,1),zlim=(.435,.56),
           xlabel=r"Loss-exposure type $\theta$",
           ylabel=r"Preference type $\varphi$",zlabel="Deductible")
    ax.set_xticks([.5]); ax.set_yticks([.5]); ax.set_zticks([.45,.50,.55])
    # The highlighted path begins at the upper-left surface corner (0,0).
    # Ordered coordinate pairs also identify the other three base corners.
    ax.text(0,0,B,r"$(0,0)$",color=NAVY,fontsize=fontsize,
            ha="right",va="bottom",zorder=8)
    for theta_corner, phi_corner in ((1,0),(0,1),(1,1)):
        ax.text(theta_corner,phi_corner,.435,
                rf"$({theta_corner},{phi_corner})$",color=NAVY,
                fontsize=fontsize-1,ha="center",va="top",zorder=8)
    ax.tick_params(labelsize=fontsize-1,pad=1,colors=MUTED)
    for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
        axis.pane.fill=False
        axis.pane.set_edgecolor(GRID)
        axis.line.set_color("#a8b5bf")
        axis._axinfo["grid"].update(color=GRID,linewidth=.6)
        axis.label.set_fontsize(fontsize)
        axis.label.set_color(NAVY)
    ax.xaxis.labelpad=8; ax.yaxis.labelpad=8; ax.zaxis.labelpad=5
    ax.text2D(.04,.96,r"$d(t,t)=h_c(t)$",transform=ax.transAxes,
              color=COPPER,fontsize=fontsize+1)
    ax.text2D(.04,.91,r"Coordinates: $(\theta,\varphi)$",transform=ax.transAxes,
              color=MUTED,fontsize=fontsize-1)
    return plotted

panel_title(.060, "A   Deductible path",
            "Pointwise choice and the feasible bridge")
panel_title(.412, "B   Bridge balance",
            r"The intercept solves $F(c)=0$")
panel_title(.700, "C   The allocation surface",
            r"Actual deductibles, with diagonal path $h_c$")

ax1 = fig.add_axes([.060, .348, .285, .382])
style(ax1)
ax1.axvspan(alpha, beta, color="#fbf6f1", zorder=0)
ax1.fill_between(bridge_t, q_interp(bridge_t), optimal_path(bridge_t),
                 color=PALE_ORANGE, zorder=2)
q_line, = ax1.plot(t_grid, q_grid, "--", color=SLATE, lw=1.8, dashes=(4,3), zorder=4)
h_line, = ax1.plot(t_grid, h_grid, color=NAVY, lw=2.3, zorder=3)
b_line, = ax1.plot(bridge_t, optimal_path(bridge_t), color=COPPER, lw=2.9, zorder=5)
for contact in (alpha, beta):
    ax1.axvline(contact, color=COPPER, lw=.8, ls=(0,(2,3)), zorder=1)
    ax1.scatter(contact, optimal_path(contact), s=28, color=COPPER,
                edgecolor=WHITE, linewidth=.8, zorder=6)
ax1.set(xlim=(.49,.67), ylim=(.445,.555), ylabel="Deductible")
ax1.set_xticks([.50,.55,.60,.65])
ax1.set_yticks([.45,.50,.55])
ax1.tick_params(labelbottom=False)
ax1.legend([q_line,h_line,b_line],
           [r"Pointwise choice $q$",r"Computed path $h_c$","Maximum-rate bridge"],
           frameon=False, loc="lower left", fontsize=9, handlelength=2.3,
           labelspacing=.55)
ax1.text(alpha,.548,r"$\alpha$",color=COPPER,ha="center",fontsize=11)
ax1.text(beta,.548,r"$\beta$",color=COPPER,ha="center",fontsize=11)

gap_ax = fig.add_axes([.060,.180,.285,.105], sharex=ax1)
style(gap_ax)
gap = 1e3*(h_grid-q_grid)
gap_ax.fill_between(t_grid,0,gap,where=gap>=0,color=PALE_ORANGE)
gap_ax.fill_between(t_grid,0,gap,where=gap<=0,color=PALE_TEAL)
gap_ax.plot(t_grid,gap,color=NAVY,lw=1.45)
gap_ax.axhline(0,color="#a8b5bf",lw=.7)
gap_ax.set(xlim=(.49,.67),ylim=(-3.8,3.8),xlabel=r"Contract rank $t$")
gap_ax.set_yticks([-3,0,3])
gap_ax.set_ylabel(r"$10^3(h_c-q)$",labelpad=6)
for contact in (alpha,beta):
    gap_ax.axvline(contact,color=COPPER,lw=.7,ls=(0,(2,3)))
gap_ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))

ax2 = fig.add_axes([.412,.245,.225,.485])
style(ax2)
scaled_f=1e9*f_grid
ax2.fill_between(c_grid,0,scaled_f,where=scaled_f>=0,color=PALE_TEAL)
ax2.fill_between(c_grid,0,scaled_f,where=scaled_f<=0,color=PALE_ORANGE)
ax2.plot(c_grid,scaled_f,color=NAVY,lw=2.4)
ax2.axhline(0,color="#a8b5bf",lw=.8)
ax2.axvline(c_star,color=COPPER,lw=1,ls=(0,(3,3)))
ax2.scatter(c_star,0,s=58,color=COPPER,edgecolor=WHITE,lw=1.2,zorder=4)
ax2.set(xlim=(c_lo,c_hi),ylim=(-1.7,1.1),
        xlabel=r"Bridge intercept $c$",ylabel=r"$10^9F(c)$")
ax2.set_xticks([.964,.966,.968])
ax2.set_yticks([-1.5,-1,-.5,0,.5,1])
ax2.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
ax2.text(.10,.70,r"$F(c)>0$",color=TEAL,fontsize=11,transform=ax2.transAxes)
ax2.text(.57,.15,r"$F(c)<0$",color=COPPER,fontsize=11,transform=ax2.transAxes)
ax2.annotate(f"$c={c_star:.5f}$",xy=(c_star,0),
             xytext=(c_star+.00042,.28),fontsize=10,color=COPPER,
             arrowprops=dict(arrowstyle="-",color=COPPER,lw=.8),
             va="center")

ax3=fig.add_axes([.675,.205,.310,.535],projection="3d",computed_zorder=False)
im=draw_surface(ax3,fontsize=10)
cax=fig.add_axes([.725,.145,.220,.015])
cb=fig.colorbar(im,cax=cax,orientation="horizontal",ticks=[.45,.50,.55])
cb.ax.tick_params(length=2.5,pad=3,labelsize=9)
cb.outline.set_visible(False)
cb.set_label(r"Actual deductible $d(\theta,\varphi)$",fontsize=10,labelpad=5)

fig.add_artist(plt.Line2D([.060,.945],[.080,.080],
                        transform=fig.transFigure,color=GRID,lw=1))
fig.text(.060,.040,
         r"$\varepsilon=2\times10^{-8}$     "
         r"$\eta=10^{-6}$     $K=0.8$     $J=[0.45,\,0.55]$",
         color=MUTED,fontsize=10,va="center")
fig.text(.945,.040,
         r"Independent uniform types on $[0,1]^2$",
         color=MUTED,fontsize=10,ha="right",va="center")
fig.savefig(HERE/"family-designed-preview.png",dpi=180)
fig.savefig(HERE/"family-designed-preview.pdf")
plt.close(fig)

# A larger, separate surface view is easier to read and rotate in MATLAB.
surface_fig=plt.figure(figsize=(10.4,8.2),facecolor=WHITE)
surface_fig.text(.065,.940,"The insurance allocation surface",
                 fontsize=22,color=NAVY,weight="bold")
surface_fig.text(.065,.890,
                 "A menu for two-dimensional buyer types, with its diagonal path highlighted",
                 fontsize=12,color=MUTED)
large_ax=surface_fig.add_axes([.025,.130,.810,.710],
                              projection="3d",computed_zorder=False)
large_im=draw_surface(large_ax,fontsize=12)
large_bar_ax=surface_fig.add_axes([.875,.300,.018,.390])
large_bar=surface_fig.colorbar(large_im,cax=large_bar_ax,ticks=[.45,.50,.55])
large_bar.outline.set_visible(False)
large_bar.ax.tick_params(length=3,colors=MUTED,labelsize=10)
large_bar.set_label("Deductible",fontsize=11,color=NAVY,labelpad=12)
surface_fig.add_artist(plt.Line2D([.065,.930],[.100,.100],
                                 transform=surface_fig.transFigure,color=GRID,lw=1))
surface_fig.text(.065,.055,
                 r"$\theta,\varphi\in[0,1]$     $J=[0.45,\,0.55]$     $K=0.8$",
                 color=MUTED,fontsize=10)
surface_fig.text(.930,.055,"NUMERICAL ILLUSTRATION",
                 color=MUTED,fontsize=8.5,ha="right")
surface_fig.savefig(HERE/"family-surface-3d-preview.png",dpi=200)
surface_fig.savefig(HERE/"family-surface-3d-preview.pdf")
plt.close(surface_fig)
print(f"c={c_star:.10f}, alpha={alpha:.8f}, beta={beta:.8f}")
print(f"max gap={np.max(np.abs(gap)):.7f} per mille; "
      f"diagonal identity error={diagonal_error:.3e}")
print(f"F residual={bridge_balance(c_star):.3e}; rank margin={min_rank_slope:.6f}")

