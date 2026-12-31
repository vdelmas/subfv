# One composite image: the T_inferno.png of each run side by side, titled,
# with the shared 200-30000 K colour bar (PNG of cbar_Tpg.pdf) underneath.
# Usage: python3 make_T_table.py <out.png> <cbar.png> <run_dir>:<title> ...
import sys
from PIL import Image, ImageDraw, ImageFont

out, cbar_path, runs = sys.argv[1], sys.argv[2], sys.argv[3:]
panels = [(Image.open(f"{r.split(':')[0]}/T_inferno.png").convert("RGB"), r.split(':', 1)[1])
          for r in runs]
w, h = panels[0][0].size
header, gap = 70, 20
try:
    font = ImageFont.truetype("DejaVuSans.ttf", 40)
except OSError:
    font = ImageFont.load_default()

cbar = Image.open(cbar_path).convert("RGB")
cbar_w = int(0.55 * (len(panels) * w + (len(panels) - 1) * gap))
cbar = cbar.resize((cbar_w, int(cbar.height * cbar_w / cbar.width)))

width = len(panels) * w + (len(panels) - 1) * gap
table = Image.new("RGB", (width, header + h + cbar.height), "white")
draw = ImageDraw.Draw(table)
for k, (im, title) in enumerate(panels):
    x0 = k * (w + gap)
    table.paste(im, (x0, header))
    tw = draw.textlength(title, font=font)
    draw.text((x0 + (w - tw) / 2, 12), title, fill="black", font=font)
table.paste(cbar, ((width - cbar_w) // 2, header + h))
table.save(out)
print("saved", out, table.size)
