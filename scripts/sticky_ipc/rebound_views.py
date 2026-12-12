"""Shared-clock plots and orthographic views of accepted soft-ball states."""
from functools import lru_cache

import imageio_ffmpeg
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter


INK, GRAY = "#172f45", "#52697a"
GOLD, SKY, TEAL, RED = "#a65b06", "#3363b4", "#00776c", "#b53d64"


def plots(tracks, other, out):
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.75))
    fig.subplots_adjust(left=.065, right=.975, bottom=.17, top=.75, wspace=.31)
    for ax, title in zip(axes, ("Impact and rebound", "After separation", "Thin film at 30°")):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(color="#dfe7eb", lw=.65)
        ax.set_title(title, loc="left", color=INK, fontsize=12, weight="bold", pad=10)
        ax.tick_params(colors=GRAY, length=0, labelsize=9, pad=6)
        ax.set_xlabel("Time (ms)", color=GRAY, fontsize=10)
    for ax, limits in zip(axes[:2], ((0, 18), (18, 60))):
        ax.set_xlim(*limits)
        ax.set_xticks(np.linspace(*limits, 7))
        ax.set_ylabel("Relative velocity (m/s)", color=GRAY, fontsize=10)
        ax.axhline(0, color=GRAY, lw=.75)
        for tr in other:
            ax.plot(1e3*tr.values[:, 0], tr.values[:, 2], color="#b2b8bf", lw=.9)
        for track, name, _, color in tracks:
            ax.plot(1e3*track.values[:, 0], track.values[:, 2], label=name, color=color, lw=2,
                    ls="--" if track.eps is not None else "-")
    axes[0].axvspan(6, 12, lw=0, color=GOLD, alpha=.09)
    axes[0].text(9, -1.32, "fit", ha="center", color=GOLD)
    all_tracks = [tr for tr, *_ in tracks]+other
    limits = [tr.values[tr.values[:, 0] >= .018-1e-12, 2] for tr in all_tracks]
    axes[1].set_ylim(min(-.15, np.min(limits)*1.1), np.max(limits)*1.1)
    ax = axes[2]
    thin = next(tr for tr, *_ in tracks if tr.arm == "thin_liquid")
    t, d, v, _ = thin.values[thin.values[:, 0] >= .018-1e-12].T
    coast = d[0]+v[0]*(t-t[0])
    ax.set_xlim(18, 61)
    ax.set_xticks(np.arange(18, 61, 7))
    ax.set_ylabel("Center distance (mm)", color=GRAY, fontsize=10)
    ax.fill_between(t*1e3, d*1e3, coast*1e3, color=TEAL, alpha=.12)
    ax.plot(t*1e3, coast*1e3, "--", lw=1.6, color=GRAY, label="Constant velocity from 18 ms")
    ax.plot(t*1e3, d*1e3, color=TEAL, lw=2)
    ax.annotate("", (60, d[-1]*1e3), (60, coast[-1]*1e3), arrowprops=dict(arrowstyle="<->", color=INK))
    ax.text(.93, .17, f"At 60 ms: +{(coast[-1]-d[-1])*1e3:.2f} mm",
            transform=ax.transAxes, ha="right", color=INK, fontsize=10)
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=len(tracks),
               frameon=False, fontsize=10)
    fig.savefig(out/"curves.png", dpi=170)
    plt.close(fig)


def projection(tr, i, size, px_mm):
    """Plot the actual P1 faces and a translucent projected particle count."""
    w, h = size
    xyz = tr.data["x"][tr.outer[i]]*(1e3*px_mm)
    xy = xyz[:, :2]*[1, -1]+[w/2, h/2]
    if (xy < 0).any() or (xy >= [w, h]).any():
        raise ValueError("Camera cropped a ball or liquid particle")
    faces = tr.data["tri"]
    a, b, c = xyz[faces].transpose(1, 0, 2)
    normals = np.cross(b-a, c-a)
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    diffuse = np.maximum(0, normals @ [-.37, .57, .73])
    spec = np.maximum(0, normals @ [-.20, .31, .93])**24
    rgb = np.clip([125, 60, 29]+np.outer(diffuse, [127, 121, 67])+np.outer(spec, [52, 59, 56]), 0, 255)
    gel = Image.new("RGB", size, "white")
    draw = ImageDraw.Draw(gel)
    for j in np.argsort(a[:, 2]+b[:, 2]+c[:, 2]):
        if normals[j, 2] > 0:
            draw.polygon(xy[faces[j]].ravel().tolist(), fill=tuple(rgb[j].astype(int)))
    if not tr.nf:
        return gel
    spacing = tr.info["dx_m"]*1e3*px_mm
    counts = np.zeros((h, w), dtype=np.float32)
    x, y = xy[:tr.nf].astype(int).T
    np.add.at(counts, (y, x), 1.)
    density = gaussian_filter(counts, .39*spacing, mode="constant")*spacing**2
    # Optical depth here is display-only. Keep the gel visible through the film.
    values = np.asarray(gel)
    alpha = (1.-np.exp(-.48*density))*np.where(values[:, :, 2] == 255, .95, .17)
    blue = [36, 159, 207]+np.exp(-density[:, :, None]*.08)*[58, 43, 25]
    return Image.fromarray((values+(blue-values)*alpha[:, :, None]).astype(np.uint8))


@lru_cache
def font(size, bold=False):
    return ImageFont.truetype(findfont(FontProperties(family="DejaVu Sans",
                                                     weight="bold" if bold else "normal")), size)


def scale_bar(draw, x, y, px_mm):
    draw.line((x, y, x+5*px_mm, y), fill=INK, width=3)
    draw.text((x+5*px_mm+9, y), "5 mm", font=font(16), fill=GRAY, anchor="lm")


def plate(tracks, out, times_ms=(6, 14, 30, 60)):
    times = tracks[0][0].values[:, 0]
    samples = [int(np.argmin(abs(times-ms*.001))) for ms in times_ms]
    widths = (240, 328, 408, 612)
    row_h, left = 244, 268
    sheet = Image.new("RGB", (left+sum(widths)+24, 138+row_h*len(tracks)), "white")
    draw = ImageDraw.Draw(sheet)
    for r, (track, name, sub, color) in enumerate(tracks):
        cy = 80+r*row_h+row_h//2
        draw.line((20, cy-row_h//2, sheet.width-20, cy-row_h//2), fill="#dce5ea")
        draw.rectangle((28, cy-22, 33, cy+23), fill=color)
        draw.text((48, cy-14), name, fill=color, font=font(21, True), anchor="lm")
        draw.text((48, cy+15), sub, fill=GRAY, font=font(18), anchor="lm")
    x = left
    for i, width in zip(samples, widths):
        sizes = [np.abs(track.tr.data["x"][track.tr.outer[i], :, :2]).max(axis=0) for track, *_ in tracks]
        px_mm = float((np.array([width-32, row_h-26])/(2e3*np.max(sizes, axis=0))).min())
        draw.text((x+width/2, 22), f"{times[i]*1000:g} ms", font=font(23, True), anchor="mm", fill=INK)
        scale_bar(draw, x+width/2-2.5*px_mm-25, 56, px_mm)
        for r, (track, *_) in enumerate(tracks):
            image = projection(track.tr, i, (width*2, (row_h-2)*2), px_mm*2)
            sheet.paste(image.resize((width, row_h-2), Image.Resampling.LANCZOS), (x, 81+r*row_h))
        x += width
    draw.text((28, sheet.height-27), "XY projection     /     Gel surface in gold, projected liquid in blue. "
              "    /     Shared scale within each column.", font=font(18), anchor="lm", fill=GRAY)
    sheet.save(out/"keyframes.png")


def movie(tracks, path):
    encoder = imageio_ffmpeg.write_frames(str(path), (1536, 1080), fps=30, codec="libx264",
                                          pix_fmt_out="yuv420p", macro_block_size=2,
                                          ffmpeg_log_level="error", output_params=["-threads", "2"])
    try:
        encoder.send(None)
        for i, t in enumerate(tracks[0][0].values[:, 0]):
            frame = Image.new("RGB", (1536, 1080), "#edf2f5")
            draw = ImageDraw.Draw(frame)
            draw.text((26, 33), "Film-coated soft balls", font=font(28, True), anchor="lm", fill=INK)
            draw.text((435, 33), "Gel surface  /  Projected liquid", font=font(19), anchor="lm", fill=GRAY)
            px_mm = 13.4
            scale_bar(draw, 790, 33, px_mm)
            draw.text((1155, 33), f"{t*1e3:4.1f} ms", font=font(28, True), anchor="rm", fill=INK)
            draw.text((1215, 33), "Relative velocity  (m/s)", font=font(20), anchor="lm", fill=GRAY)
            for n, (track, name, sub, color) in enumerate(tracks):
                y = 67+250*n
                draw.rounded_rectangle((16, y, 1520, y+240), radius=15, fill="white")
                draw.text((36, y+50), name, fill=color, font=font(21, True), anchor="lm")
                draw.text((36, y+82), sub, fill=GRAY, font=font(18), anchor="lm")
                frame.paste(projection(track.tr, i, (924, 232), px_mm), (244, y+4))
                _, d, v, _ = track.values[i]
                draw.text((36, y+152), f"Centers   {d*1e3:.2f} mm", fill=INK, font=font(18), anchor="lm")
                draw.text((36, y+185), f"Velocity   {v:+.3f} m/s", fill=INK, font=font(18), anchor="lm")
                for tick in (-1, 0, 1):
                    level = y+100-60*tick
                    draw.line((1216, level, 1480, level), fill=GRAY if tick == 0 else "#dae4eb")
                    draw.text((1206, level), str(tick), font=font(15), anchor="rm", fill=GRAY)
                for ms in (0, 30, 60):
                    draw.text((1216+4.4*ms, y+216), f"{ms} ms", font=font(14), anchor="mm", fill=GRAY)
                curve = [(1216+4400*s, y+100-60*u) for s, _, u, _ in track.values[:i+1]]
                draw.line(curve, fill=color, width=3)
                x, z = curve[-1]
                draw.ellipse((x-5, z-5, x+5, z+5), fill=color)
            encoder.send(frame.tobytes())
    finally:
        encoder.close()


def lineup(native, best):
    return [(native["dry"], "Dry", "No liquid", INK),
              (best, "Sticky IPC", f"Normal  εc = {best.eps:g}", GOLD),
              (native["no_wetting"], "Thin film  90°", "0.01 Pa·s", SKY),
              (native["thin_liquid"], "Thin film  30°", "0.01 Pa·s", TEAL),
              (native["thick_liquid"], "Viscous film  30°", "1.00 Pa·s", RED)]


def calibrated(native, best, sticky, out, video):
    tracks = lineup(native, best)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))
    fig.subplots_adjust(left=.061, right=.975, bottom=.16, top=.75, wspace=.30)
    thin = native["thin_liquid"]
    for j, (ax, title) in enumerate(zip(axes, ("First rebound", "Opening speed", "Center distance"))):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(color="#dfe7eb", lw=.65)
        ax.set_title(title, loc="left", color=INK, fontsize=12, weight="bold", pad=10)
        ax.tick_params(colors=GRAY, length=0, labelsize=9, pad=6)
        ax.set_xlabel("Time (ms)", color=GRAY, fontsize=10)
        ax.set_ylabel("Relative velocity (m/s)" if j < 2 else "Distance (mm)", color=GRAY)
        ax.set_xlim((0, 18.5) if not j else (18, 61))
        ax.set_xticks(np.arange(0, 19, 3) if not j else np.arange(18, 61, 7))
        for tr in sticky:
            if tr is not best and tr.eps:
                ax.plot(1e3*tr.values[:, 0], tr.values[:, 2] if j < 2 else 1e3*tr.values[:, 1],
                        color="#b2b8bf", lw=1)
        for tr, name, _, color in tracks[:4]:
            if j and tr is native["dry"]:
                continue
            t = tr.values[:, 0]*1e3
            val = tr.values[:, 2] if j < 2 else tr.values[:, 1]*1e3
            ax.plot(t, val, lw=2, label=name, color=color, ls="--" if tr is best else "-")
            if tr is best or tr is thin:
                i = -1 if j else np.argmin(abs(t-18))
                ax.scatter(t[i], val[i], color=color, marker="o" if tr is thin else "s", s=26, zorder=4)
        if j == 0:
            ax.axvline(18, ls=":", color=INK, lw=1)
            ax.text(17.6, -1.1, "match at 18 ms", color=GRAY, ha="right", fontsize=9)
        elif j == 1:
            ax.set_ylim(.15, .55)
            ax.text(.94, .10, f"Wet film   {thin.values[-1, 2]:.3f} m/s", color=TEAL,
                    ha="right", transform=ax.transAxes)
        else:
            ax.set_ylim(8, 32)
            diff = 1e3*(best.values[-1, 1]-thin.values[-1, 1])
            ax.annotate("", (60, best.values[-1, 1]*1e3), (60, thin.values[-1, 1]*1e3),
                        arrowprops=dict(arrowstyle="<->", color=INK))
            ax.text(.94, .10, f"Difference at 60 ms   {diff:+.2f} mm", color=INK,
                    ha="right", transform=ax.transAxes)
    axes[0].plot([], [], color="#b2b8bf", label="Other Sticky settings")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=5, frameon=False, fontsize=10)
    fig.savefig(out/"curves.png", dpi=165)
    plt.close(fig)
    plate(tracks, out, (6, 18, 30, 60))
    if video:
        movie(tracks[1:], out/"rebound.mp4")


def render(native, sticky, best, out, video):
    tracks = lineup(native, best)
    plots(tracks, [t for t in sticky if t is not best], out)
    plate(tracks, out)
    if video:
        movie(tracks[1:], out/"rebound.mp4")
