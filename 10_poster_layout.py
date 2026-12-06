# 10_poster_layout.py
# writes poster_layout.html: the 48 x 36 in poster with every section as an empty box
# open it in a browser to see the layout, or print to PDF at 48 x 36 in
# no text, no figures, just the boxes in the right spots
# Claude generated this, I did not write it myself.

W, H = 4608, 3456          # px at 96 px per inch
NAVY, BAR = "#13294B", "#1F4E79"

# each column is a list of (section name, rough height in px)
left = [
    ("Introduction", 300), ("2,3-butanediol card | acetoin card", 150),
    ("Reservoir diagram", 260), ("Question & Hypothesis", 260),
    ("Variables", 160), ("Prediction: pathway by hand", 360),
    ("Does the real strain have the pathway? (gene table)", 260),
    ("Model setup: FBA + reservoir oxygen", 380),
]
center = [
    ("Materials (3 boxes)", 180), ("Engineering Methodology (6 panels)", 460),
    ("Results tiles (6)", 150), ("Figs 1-3", 520), ("Figs 4-6", 520),
    ("Robustness checks table", 380),
]
right = [
    ("Statistics: fit to real cultures", 520), ("Pass / Fail Ledger", 560),
    ("Conclusions & Discussion", 300), ("Why it matters for growers", 200),
    ("Limitations & Future Work", 230), ("References (APA)", 420),
]


def box(name, h):
    # a header bar plus an empty dashed box under it
    return (f'<div class="sec"><div class="bar">{name}</div>'
            f'<div class="empty" style="height:{h}px"></div></div>')


def column(width, items):
    inner = "".join(box(n, h) for n, h in items)
    return f'<div class="col" style="width:{width}px">{inner}</div>'


timeline = "".join('<div class="tl"></div>' for _ in range(8))

html = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Poster layout</title>
<style>
body{{margin:0}}
.page{{width:{W}px;height:{H}px;box-sizing:border-box;background:#F7F9FB;
  font-family:Arial,Helvetica,sans-serif;display:flex;flex-direction:column}}
.banner{{background:{NAVY};padding:44px 72px;display:flex;gap:48px;align-items:center}}
.slot{{border:3px dashed #9aa8b8;border-radius:14px;background:#fff;height:400px}}
.title{{flex:1;height:400px;border:3px dashed #5b7aa6;border-radius:14px}}
.main{{flex:1;padding:34px 72px 24px;display:flex;gap:60px;min-height:0}}
.col{{display:flex;flex-direction:column;justify-content:space-between;gap:12px}}
.bar{{background:{BAR};color:#fff;font-weight:700;font-size:40px;padding:10px 24px;border-radius:6px}}
.empty{{border:2px dashed #9aa8b8;border-radius:8px;margin-top:8px;background:#fff}}
.tlrow{{display:flex;gap:14px;padding:0 72px 40px}}
.tl{{flex:1;height:110px;border:2px dashed #1F4E79;border-radius:10px;background:#fff}}
</style></head><body>
<div class="page">
  <div class="banner">
    <div class="slot" style="width:420px"></div>
    <div class="title"></div>
    <div class="slot" style="width:420px"></div>
    <div class="slot" style="width:720px"></div>
  </div>
  <div class="main">
    {column(1120, left)}
    {column(2104, center)}
    {column(1120, right)}
  </div>
  <div class="tlrow">{timeline}</div>
</div>
</body></html>"""

with open("poster_layout.html", "w", encoding="utf-8") as f:
    f.write(html)
print("wrote poster_layout.html")
