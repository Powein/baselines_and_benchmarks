"""Compose the calibrated comparison from report manifests and accepted-pose renders."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

import imageio_ffmpeg
import numpy as np
from PIL import Image, ImageDraw, ImageFont

from sphbench.io import read_json, save_json, sha256
from .demo_render import frames, revision, source, tile


FPS = 30
SIZE = (1920, 1080)
INK, SLATE, FAINT = "#102c40", "#4a6374", "#dbe4e9"
OCHRE, BLUE, PLUM = "#a64e15", "#006f99", "#96486b"
LEFT, RIGHT = 72, 984


@lru_cache(None)
def face(size, bold):
    from matplotlib.font_manager import FontProperties, findfont
    return ImageFont.truetype(findfont(FontProperties(family="DejaVu Sans",
                              weight="bold" if bold else "normal")), size)


def text(img, xy, label, size=31, color=INK, bold=False, align="lm"):
    draw = ImageDraw.Draw(img)
    opts = dict(font=face(size, bold), anchor=align)
    x, y, u, v = draw.textbbox(xy, label, **opts)
    if x < 0 or u > img.width or y < 0 or v > img.height:
        raise ValueError(f"Caption outside the image: {label}")
    draw.text(xy, label, fill=color, **opts)


def page(section, title, clock=None):
    img = Image.new("RGB", SIZE, "white")
    text(img, (LEFT, 50), section, 24, BLUE, True)
    text(img, (LEFT, 116), title, 53, INK, True)
    if clock is not None:
        text(img, (1848, 111), f"{clock:.1f} ms", 39, INK, True, "rm")
    return img


def footer(img, line, note):
    ImageDraw.Draw(img).line((LEFT, 925, 1848, 925), fill=FAINT, width=2)
    text(img, (LEFT, 974), line, 33, INK, True)
    text(img, (LEFT, 1030), note, 25, SLATE)


def chart(img, bounds, traces, xlim, ylim, xs, ys, unit, marker=None):
    """Progressive traces on fixed axes. Coordinates and labels are in display units."""
    x0, y0, x1, y1 = bounds
    def xy(t, value):
        return (x0+(t-xlim[0])/(xlim[1]-xlim[0])*(x1-x0),
                y1-(value-ylim[0])/(ylim[1]-ylim[0])*(y1-y0))
    draw = ImageDraw.Draw(img)
    for tick in ys:
        _, y = xy(0, tick)
        draw.line((x0, y, x1, y), fill=FAINT, width=2)
        text(img, (x0-20, y), f"{tick:g}", 22, SLATE, align="rm")
    for tick in xs:
        x, _ = xy(tick, 0)
        text(img, (x, y1+32), f"{tick:g}", 22, SLATE, align="mm")
    text(img, (x0, y0-41), unit, 25, INK, True)
    text(img, ((x0+x1)//2, y1+75), "Time (ms)", 24, SLATE, align="mm")
    if marker is not None:
        x, _ = xy(marker, 0)
        draw.line((x, y0, x, y1), fill=SLATE, width=2)
    for t, values, color in traces:
        points = [xy(x, y) for x, y in zip(t, values)]
        if len(points) > 1:
            draw.line(points, fill=color, width=5, joint="curve")
        x, y = points[-1]
        draw.ellipse((x-8, y-8, x+8, y+8), fill=color)


def table(path, key, value):
    with path.open(encoding="utf-8", newline="") as f:
        return [row for row in csv.DictReader(f) if row[key] == value]


def track(path, ident, columns, count, dt_ms):
    rows = table(path, "run_id", ident)
    data = np.array([[float(r[c]) for c in ["t_s", *columns]] for r in rows])
    if (len(data) != count or not np.isfinite(data).all()
            or not np.allclose(data[:, 0]*1e3, np.arange(count)*dt_ms, rtol=0, atol=1e-9)):
        raise ValueError(f"Unmatched track {ident}")
    data[:, 0] *= 1e3
    return data


class Demo:
    def __init__(self, reports, cache, bridges):
        self.cache = cache
        s = reports/"baseline_sticky_ipc"
        c = s/"calibrated"
        b = reports/"baseline_bridge_reference"
        val = read_json(c/"validation.json")
        self.params = val["selected"]
        self.ids = {r["arm"]: r["run_id"] for r in val["sources"] if r["solver"] != "sticky_ipc"}
        self.ids["sticky"] = val["selected_run_id"]
        self.balls = [track(c/"validation.csv", self.ids[k], ["distance_m", "speed_m_s"], 301, .2)
                      for k in ("sticky", "thin_liquid")]
        if np.max(abs(self.balls[0][90, 1:]/self.balls[1][90, 1:]-1)) >= .01:
            raise ValueError("Revisit the 1% match caption")
        strips = read_json(s/"strips.json")
        dry, = [r for r in strips["sources"] if r["run_id"] == strips["selected"]]
        wet, = [r for r in strips["sources"] if r["arm"] == "hydrophilic"]
        if abs(dry["gap16_mm"]-wet["gap16_mm"]) >= .001 or wet["gap8_mm"] <= 2.4:
            raise ValueError("Check the matched-tip and flare captions")
        self.strips = dry, wet
        self.ids.update(sheet=dry["run_id"], film=wet["run_id"])
        self.gaps = [track(s/"strips.csv", r["run_id"], ["tip_gap_mm"], 51, .4) for r in self.strips]
        dwell = read_json(b/"dwell.json")
        self.ref = dwell["references"]
        self.pauses = {r["arm"]: r for r in dwell["runs"] if r["status"] == "completed"
                       and r["peak_um"] == 1700 and r["dt_s"] == .0002}
        self.bridge = {}
        for run in bridges:
            tr, case = source(run)
            arm = case["arm_id"]
            if self.pauses[arm]["run_id"] != run.name:
                raise ValueError("Expected the audited 1.70 mm dwell pair")
            self.ids[arm] = run.name
            self.bridge[arm] = tr, track(b/"dwell.csv", run.name, ["gap_mm", "spans"], 541, .2)
        if set(self.bridge) != {"brief", "held"}:
            raise ValueError("Missing bridge arm")
        if (self.pauses["brief"]["switches"] != 0 or self.pauses["held"]["switches"] != 1
                or self.pauses["held"]["after"]["spanning_fraction"] != 0
                or self.ref["willett_limit_mm"] >= 1.7 or self.ref["sticky_range_mm"] <= 1.7):
            raise ValueError("The dwell comparison no longer supports the captions")
        self.sources = {p.name: sha256(p) for p in (c/"validation.json", c/"validation.csv",
                        s/"strips.json", s/"strips.csv", b/"dwell.json", b/"dwell.csv")}

    def picture(self, key, view, i):
        with Image.open(tile(self.cache, self.ids[key], view, i)) as img:
            return img.convert("RGB")

    def spheres(self, i, view, *, cover=False):
        fit = i == 90
        title = "Calibrate the first rebound" if view == "impact" else "Follow the separation"
        img = (page("WET CONTACT     /     CONTROLLED COMPARISONS", "What does the liquid change?")
               if cover else page("01    /    SOFT SPHERES", title, .2*i))
        for key, x, color, data, name in zip(("sticky", "thin_liquid"), (LEFT, RIGHT), (OCHRE, BLUE),
                self.balls, ("Sticky IPC   /   normal adhesion", "Ours   /   resolved liquid film")):
            text(img, (x, 201), name, 30, color, True)
            img.paste(self.picture(key, view, i), (x, 239))
            _, d, v = data[i]
            text(img, (x, 869), f"{v:+.3f} m/s", 40, color, True)
            text(img, (x+864, 869), f"{d*1e3:.2f} mm", 40, INK, True, "rm")
        if cover:
            line = "The spheres separate at nearly the same speed. What happens next?"
            note = "Relative axial velocity and center distance at 18 ms. Both views use the same scale."
        elif fit:
            line = "At 18 ms, both speed and center distance agree within 1%."
            note = "The fit uses opening speed at a comparable distance. The impact histories still differ."
        elif i == 300:
            speed_drop = 100*(1-self.balls[1][i, 2]/self.balls[1][90, 2])
            delta = (self.balls[0][i, 1]-self.balls[1][i, 1])*1e3
            line = f"With a liquid film, the opening speed drops {speed_drop:.1f}% after the match."
            note = f"At 60 ms the wet centers are {delta:.2f} mm closer together. The liquid still spans the gap."
        elif view == "impact":
            line = "Same solid mesh, material and impact speed. The wet pair also carries liquid."
            note = "6,144 tetrahedra     /     1.50 m/s approach     /     22,820 liquid particles in the wet case"
        else:
            line = "Beyond the fitted adhesion range, the dry spheres coast."
            note = "Wider view for both pairs. The wet spheres exchange momentum with the moving liquid."
        footer(img, line, note)
        return img

    def curves(self):
        img = page("01    /    CALIBRATION CHECK", "The wet spheres keep slowing down")
        for x, color, label in ((LEFT, OCHRE, "Sticky IPC   /   normal term"), (810, BLUE, "Ours   /   30° film")):
            text(img, (x, 225), label, 31, color, True)
        for j, (lo, hi, a, b, x, y) in enumerate(((0, 18, -1.5, 1., [0, 3, 6, 9, 12, 15, 18],
                                                   [-1.5, -1, -.5, 0, .5, 1]),
                                                  (18, 60, .2, .5, [18, 25, 32, 39, 46, 53, 60],
                                                   [.2, .3, .4, .5]))):
            r = slice(lo*5, hi*5+1)
            traces = [(data[r, 0], data[r, 2], col) for data, col in zip(self.balls, (OCHRE, BLUE))]
            chart(img, (147+895*j, 375, 886+895*j, 784), traces, (lo, hi), (a, b), x, y,
                  ("Impact and rebound (m/s)", "After the match (m/s)")[j])
        _, da, eps, _ = self.params
        footer(img, f"Selected normal adhesion     /     εc = {eps:g}     /     range = {da*1e3:g} mm",
               "Normal term from Fang et al. (2024) in a P1 solver. Six ranges from 0.129 to 2.580 mm. Fit uses the first 18 ms.")
        return img

    def strips_frame(self, i):
        img = page("02    /    CLAMPED STRIPS", "Match the tips. Compare the bend.", .4*i)
        traces = []
        for k, key in enumerate(("sheet", "film")):
            x = LEFT+510*k
            color = (OCHRE, BLUE)[k]
            text(img, (x, 197), ("Sticky IPC   /   refit", "Ours   /   30° bridge")[k], 30, color, True)
            img.paste(self.picture(key, "strip", i), (x, 235))
            traces.append((*self.gaps[k][:i+1].T, color))
        chart(img, (1180, 278, 1812, 597), traces, (0, 20), (0, 3.2), range(0, 21, 4),
              [0, 1, 2, 3], "Tip gap (mm)", i*.4)
        for k, data in enumerate(self.gaps):
            y = 755+72*k
            color = (OCHRE, BLUE)[k]
            text(img, (1150, y), ("Sticky IPC", "Ours")[k], 28, color, True)
            text(img, (1805, y), f"{data[i, 1]:.4f} mm", 33, color, True, "rm")
        if i == 40:
            diff = self.strips[1]["midspan16_mm"]-self.strips[0]["midspan16_mm"]
            footer(img, f"The tip gaps nearly match. Wet strips bend {diff:.2f} mm farther inward at midspan.",
                   "Inward displacement is averaged across the two midsections. The fit uses only the tip gap.")
        elif 12 <= i < 40:
            footer(img, "The wet tips flare outward while the middle bends inward.",
                   "The same dry adhesion model is retuned for this scene. Both pairs start 2.40 mm apart.")
        else:
            dry = self.strips[0]
            footer(img, "Refit the dry adhesion to the tip gap at 16 ms.",
                   f"Same clamps and gravity     /     3,840 tetrahedra     /     εc = {dry['eps_c']:.6f}     /     "
                   f"range = {dry['dhat_a_m']*1e3:.2f} mm")
        return img

    def pause(self, i):
        img = page("03    /    PRESCRIBED MOTION     /     BOTH WITH LIQUID", "Can the bridge survive a pause?", i*.2)
        for k, arm in enumerate(("brief", "held")):
            x, color = (LEFT, RIGHT)[k], (BLUE, PLUM)[k]
            _, data = self.bridge[arm]
            text(img, (x, 198), f"Pause for {self.pauses[arm]['dwell_s']*1e3:g} ms", 31, color, True)
            text(img, (x+864, 198), f"Gap   {data[i, 1]:.2f} mm", 28, INK, False, "rm")
            img.paste(self.picture(arm, "bridge", i), (x, 235))
            draw = ImageDraw.Draw(img)
            xy = [(x+8+t*848/108, 838.-(d-.86)*83) for t, d, _ in data]
            draw.line(xy, fill=FAINT, width=4)
            draw.line(xy[:i+1], fill=color, width=5)
            cx, cy = xy[i]
            draw.ellipse((cx-8, cy-8, cx+8, cy+8), fill=color)
            text(img, (x, 878), "Gap history    /    0–108 ms", 23, SLATE)
        if i < 204:
            line = "Both pairs open at 50 mm/s to the same 1.70 mm gap."
            note = "Identical initial bridge, opening and return speeds. We move 24 ms of rest to the widest gap."
        elif i < 326:
            line = "Watch the bridge on the right while the spheres stand still."
            note = "The widest gap stays fixed from 40.8 to 65.2 ms. The curves show the prescribed gap over time."
        elif i < 410:
            line = "The right pair returns with two separate drops."
            note = "Bridge connectivity is measured on the original particles. Surfaces are reconstructed for display."
        else:
            line = "Same final gap. The short pause preserves a bridge."
            note = "Both pairs are back at 0.86 mm. Compare the liquid distribution and the forces at rest."
        footer(img, line, note)
        return img

    def particles(self, arm):
        tr, _ = self.bridge[arm]
        xy = tr.frame(tr.outer[540]).x[:, :2]*1e3
        pix = (xy*[177, -177]+[432, 218])*2
        img = Image.new("RGB", (1728, 872), "#eff4f7")
        draw = ImageDraw.Draw(img)
        for tri in pix[tr.data["tri"]]:
            draw.polygon(tri.ravel().tolist(), fill="#eaa667")
        for x, y in pix[:tr.nf]:
            draw.ellipse((x-17, y-17, x+17, y+17), fill=BLUE, outline="white", width=2)
        return img.resize((864, 436), Image.Resampling.LANCZOS)

    def forces(self):
        img = page("03    /    AT REST     /     PROJECTED PARTICLES", "The same pose can carry different forces")
        for k, arm in enumerate(("brief", "held")):
            x, color = (LEFT, RIGHT)[k], (BLUE, PLUM)[k]
            r = self.pauses[arm]
            sizes = " + ".join(map(str, r["final_cluster_sizes"]))
            text(img, (x, 194), f"{r['dwell_s']*1e3:g} ms pause", 29, color, True)
            text(img, (x+864, 194), sizes+" particles", 26, SLATE, False, "rm")
            img.paste(self.particles(arm), (x, 228))
            for j, (label, val, paint) in enumerate((
                    ("Ours", r["after"]["mean_mN"], color),
                    ("Sticky IPC   /   fitted at rest", self.ref["sticky_return_mN"], OCHRE),
                    ("Willett + rupture rule", 0., SLATE))):
                y = 722+j*72
                text(img, (x, y), label, 29, paint, True)
                text(img, (x+864, y), f"{abs(val):.3f} mN", 31, paint, True, "rm")
        footer(img, "The two pauses give identical predictions within each simplified model.",
               f"Sticky range {self.ref['sticky_range_mm']:.3f} mm, initial pull matched. "
               f"Both gaps exceed the {self.ref['willett_limit_mm']:.3f} mm rupture limit. Final 6 ms means.")
        return img

    def materials(self):
        img = page("04    /    MATERIAL CONTROLS     /     OUR SOLVER", "Change the film, keep the impact", 60)
        for j, (arm, label, result) in enumerate((
                ("no_wetting", "90°     /     0.01 Pa·s", "Detaches on one side"),
                ("thin_liquid", "30°     /     0.01 Pa·s", "Stretches across the gap"),
                ("thick_liquid", "30°     /     1.00 Pa·s", "The spheres stay close"))):
            y = 191+238*j
            # All use the same wide view. Only blank rows above and below are cropped.
            pic = self.picture(arm, "coast", 300).crop((0, 178, 864, 398))
            img.paste(pic, (LEFT, y))
            text(img, (1010, y+69), label, 30, BLUE, True)
            text(img, (1010, y+134), result, 39, INK, True)
        footer(img, "Contact angle and viscosity change how liquid connects the spheres.",
               "Same liquid mass and initial particles. The 90° control retains surface tension.")
        return img


def sequence(demo):
    """Each item is a real pose or a still hold. No interpolated motion."""
    yield "Opening", demo.spheres(90, "impact", cover=True), 101
    for i in frames("impact"):
        yield "Rebound fit", demo.spheres(i, "impact"), 92 if i == 90 else 1
    for i in frames("coast"):
        yield "Separation", demo.spheres(i, "coast"), 94 if i == 300 else 1
    yield "Fit check", demo.curves(), 130
    for i in frames("strip"):
        yield "Strip motion", demo.strips_frame(i), {0: 62, 20: 65, 40: 100, 50: 36}.get(i, 3)
    for i in frames("bridge"):
        yield "Pause test", demo.pause(i), {0: 50, 204: 54, 300: 58, 540: 70}.get(i, 1)
    yield "Return forces", demo.forces(), 178
    yield "Film controls", demo.materials(), 145


def figure(demo, out):
    """Two-column paper figure. Typeset all labels and data traces as vectors in the PDF."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    with plt.rc_context({"font.size": 7.2, "text.color": INK, "axes.labelcolor": INK, "pdf.fonttype": 42}):
        fig = plt.figure(figsize=(7.1, 5.95))
        grid = fig.add_gridspec(3, 3, width_ratios=[1, 1, .95], height_ratios=[1, 1.24, 1.06],
                                left=.01, right=.977, bottom=.072, top=.912, hspace=.68, wspace=.13)
        heads = ("a    Rebound matched at 18 ms", "b    Tip gap matched at 16 ms",
                 "c    Same 1.70 mm peak gap, different pauses")
        for r, title in enumerate(heads):
            y = grid[r, 0].get_position(fig).y1
            fig.text(.014, y+.058, title, fontsize=9, weight="bold")
            for j, name in enumerate(("Sticky IPC  ·  normal term", "Resolved liquid")):
                ax = fig.add_subplot(grid[r, j])
                color = (OCHRE, BLUE)[j]
                if r == 0:
                    pic = demo.picture(("sticky", "thin_liquid")[j], "coast", 300).crop((0, 92, 864, 484))
                    name += "   /   60 ms"
                elif r == 1:
                    pic = Image.new("RGB", (970, 648), "white")
                    for n, i in enumerate((20, 40)):
                        pic.paste(demo.picture(("sheet", "film")[j], "strip", i), (490*n, 0))
                        ax.text(.25+.5*n, -.015, f"{i*.4:g} ms", ha="center", va="top", transform=ax.transAxes)
                    if j == 0:
                        name = "Sticky IPC  ·  retuned"
                else:
                    arm = ("brief", "held")[j]
                    pic = demo.picture(arm, "bridge", 540)
                    color = (BLUE, PLUM)[j]
                    name = f"{demo.pauses[arm]['dwell_s']*1e3:g} ms pause   /   108 ms"
                ax.imshow(pic)
                ax.set_title(name, color=color, pad=3, fontsize=7.3, weight="bold")
                ax.axis("off")
            ax = fig.add_subplot(grid[r, 2])
            box = ax.get_position()
            ax.set_position([box.x0+.042, box.y0, box.width-.042, box.height])
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color(SLATE)
            ax.grid(axis="y", lw=.4, color=FAINT)
            ax.tick_params(length=2, labelsize=6.7, colors=SLATE)
            if r < 2:
                for j, data in enumerate((demo.balls, demo.gaps)[r]):
                    values = data[90:, :] if r == 0 else data
                    ax.plot(values[:, 0], values[:, 2-r], color=(OCHRE, BLUE)[j], lw=1.35,
                            ls="--" if not j else "-")
                ax.set(xlim=((18, 60), (0, 20))[r], xticks=([18, 30, 45, 60], [0, 8, 16, 20])[r])
                if r:
                    ax.axvline(16, color=SLATE, ls=":", lw=.7)
                ax.set_xlabel("Time (ms)", labelpad=1)
                ax.set_title(("Opening speed (m/s)", "Tip gap (mm)")[r], pad=4, fontsize=7.2)
            else:
                forces = [demo.pauses[k]["after"]["mean_mN"] for k in ("brief", "held")]
                ax.bar([0, 1], forces, color=[BLUE, PLUM], width=.46)
                ax.text(0, forces[0]-.025, f"{forces[0]:.3f}", ha="center", va="center",
                        color="white", weight="bold", fontsize=6.8)
                ax.text(1, .012, f"{forces[1]:.3f}", ha="center", color=PLUM, weight="bold", fontsize=6.8)
                ax.axhline(demo.ref["sticky_return_mN"], color=OCHRE, lw=1.25, ls="--")
                ax.text(.5, .218, "Fitted Sticky IPC", ha="center", color=OCHRE, fontsize=6.6)
                ax.set(xlim=(-.55, 1.55), ylim=(0, .26), yticks=[0, .1, .2])
                ax.set_xticks([0, 1], ["0.4 ms", "24.4 ms"])
                ax.set_xlabel("Pause duration", labelpad=1)
                ax.set_title("Return force (mN)", fontsize=7.2, pad=4)
        for ext in ("png", "pdf"):
            fig.savefig(out/f"comparison.{ext}", dpi=350)
        plt.close(fig)


def compose(demo, out):
    out.mkdir(parents=True, exist_ok=True)
    figure(demo, out)
    path = out/"comparison.mp4"
    encoder = imageio_ffmpeg.write_frames(str(path), SIZE, fps=FPS, codec="libx264", pix_fmt_out="yuv420p",
            macro_block_size=2, ffmpeg_log_level="error", quality=None,
            output_params=["-crf", "16", "-threads", "3", "-movflags", "+faststart"])
    count, chapters = 0, {}
    try:
        encoder.send(None)
        for tag, frame, duration in sequence(demo):
            if tag not in chapters:
                chapters[tag] = count
                print(tag, count, flush=True)
            pixels = frame.tobytes()
            for _ in range(duration):
                encoder.send(pixels)
            count += duration
    finally:
        encoder.close()
    if imageio_ffmpeg.count_frames_and_secs(str(path))[0] != count:
        raise ValueError("Encoder lost frames")
    save_json(out/"edit.json", dict(fps=FPS, frames=count, first_frame=chapters, sources=demo.ids,
              reports=demo.sources, render_revision=revision(), movie_sha256=sha256(path)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, default=Path("docs/reports"))
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--bridges", type=Path, required=True, nargs=2)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    compose(Demo(args.reports, args.cache, args.bridges), args.out)
