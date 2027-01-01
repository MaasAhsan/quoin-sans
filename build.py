"""Parametric source for the typeface. Two masters (Light, ExtraBold) -> variable + statics."""
import os, sys, unicodedata, math
from ufoLib2 import Font
from ufoLib2.objects import Component
from fontTools.designspaceLib import *
from fontTools.agl import UV2AGL
FAM = "Quoin Sans"
K = .60                      # curve tension: a circle is .552, higher is squarer
C, X, A, D, O = 700, 520, 745, -195, 10
t = 0.0; turn_ = .5; FL = 1          # FL: -1 while drawing a shape that will be mirrored
def U(a, b, c): return a+(b-a)*turn_*2 if turn_ <= .5 else b+(c-b)*(turn_-.5)*2   # along the Turn axis
def L(a, b): return a + (b - a) * t
def setm(v, u=None):
    global turn_
    if u is not None: turn_ = u
    global t, V, H, CV, CH, HH, S, R, DG, J1, J2
    t = v
    V, H = L(54, 168), L(48, 126)          # lowercase stem / horizontal
    CV, CH = L(58, 180), L(51, 134)        # capitals
    HH = L(47, 104)                        # horizontals in three-storey letters
    S = L(80, 46); R = S * .56; DG = L(20, 8)   # sidebearings: straight, round, diagonal
    J1, J2 = L(70, 78), L(42, 84)          # joint depth / thickness

# ---- path helpers: a path is a list of segments (2 pts = line, 4 = cubic)
def q(a, c, b, k=None):
    if not k:      # round on the NW-SE diagonal, square on the NE-SW one
        d = (2*c[0]-a[0]-b[0])*(2*c[1]-a[1]-b[1])*FL
        k = U(.58, .58, .56) if d < 0 else U(.60, .78, .95)
    return (a, (a[0]+(c[0]-a[0])*k, a[1]+(c[1]-a[1])*k), (b[0]+(c[0]-b[0])*k, b[1]+(c[1]-b[1])*k), b)
def pth(p, *st):
    out = []
    for s in st:
        if isinstance(s[0], (tuple, list)):
            seg = (p, *s) if len(s) == 3 else q(p, s[0], s[1])
        else: seg = (p, s)
        out.append(seg); p = seg[-1]
    return out
def rev(s): return [tuple(reversed(x)) for x in reversed(s)]
def split(b, u):
    m = lambda a, c: (a[0]+(c[0]-a[0])*u, a[1]+(c[1]-a[1])*u)
    p, r, s, w = b; a, c, d = m(p, r), m(r, s), m(s, w); e, f = m(a, c), m(c, d); z = m(e, f)
    return (p, a, e, z), (z, f, d, w)
def at(b, v, ax=1):
    lo, hi = 0., 1.; up = b[3][ax] > b[0][ax]
    for _ in range(50):
        m = (lo+hi)/2
        if (split(b, m)[0][3][ax] < v) == up: lo = m
        else: hi = m
    return lo
def cute(s, v, ax=1): return s[:-1] + [split(s[-1], at(s[-1], v, ax))[0]]
def cuts(s, v, ax=1): return [split(s[0], at(s[0], v, ax))[1]] + s[1:]
def joint(a, b):             # thinned arch leaving a stem
    dx, dy = b[0]-a[0], b[1]-a[1]
    return (a, (a[0]+dx*.2, a[1]+dy*.68), (b[0]-dx*.5, b[1]), b)

class G:
    def __init__(s): s.c = []; s.comp = []
    def add(s, segs, hole=False):
        pts = [p for x in segs for p in x[:-1]]
        ar = sum(a[0]*b[1]-b[0]*a[1] for a, b in zip(pts, pts[1:]+pts[:1]))
        s.c.append(rev(segs) if (ar > 0) == hole else segs); return s
    def band(s, o, i): return s.add(o + [(o[-1][-1], i[-1][-1])] + rev(i) + [(i[0][0], o[0][0])])
    def poly(s, *p): return s.add([(a, b) for a, b in zip(p, p[1:]+p[:1])])
    def rect(s, x0, y0, x1, y1): return s.poly((x0, y0), (x0, y1), (x1, y1), (x1, y0))
    def stem(s, x0, y0, x1, y1, soft='tl', r=None, f=None):
        w, h = x1-x0, y1-y0
        if r is None and h < w*.8: r = h*.9
        if r is None: rx, ry = w*U(.12, .92, .94), w*U(.12, .95, 1.9)
        elif h < w: rx, ry = r*U(.12, 1, 1.45), r*U(.12, 1, 1.06)
        else: rx = ry = r*U(.12, 1, 1)
        if f: rx = ry = w*f
        ry = min(ry, h*.98)
        if soft == 'tl': return s.add(pth((x0, y0), (x0, y1-ry), ((x0, y1), (x0+rx, y1)), (x1, y1), (x1, y0), (x0, y0)))
        return s.add(pth((x1, y1), (x1, y0+ry), ((x1, y0), (x1-rx, y0)), (x0, y0), (x0, y1), (x1, y1)))
    def ring(s, x0, y0, x1, y1, v, h):
        def o(a, b, c, d):
            m, n = (a+c)/2, (b+d)/2
            return pth((m, d), ((c, d), (c, n)), ((c, b), (m, b)), ((a, b), (a, n)), ((a, d), (m, d)))
        return s.add(o(x0, y0, x1, y1)).add(o(x0+v, y0+h, x1-v, y1-h), True)
    def map(s, f, n=0):
        s.c[n:] = [[tuple(f(*p) for p in sg) for sg in c] for c in s.c[n:]]
        return s
    def rot(s, w, h): return s.map(lambda x, y: (w-x, h-y))._fix()
    def flip(s, w, n=0): return s.map(lambda x, y: (w-x, y), n)._fix(n)
    def _fix(s, n=0):
        # mirroring inverts winding, rotation does not; normalise using the first contour
        pts = [p for x in s.c[n] for p in x[:-1]]
        if sum(a[0]*b[1]-b[0]*a[1] for a, b in zip(pts, pts[1:]+pts[:1])) < 0: s.c[n:] = [rev(c) for c in s.c[n:]]
        return s
    def diag(s, x0, y0, x1, y1, th):       # left edges at both ends, true thickness th
        w = hw(x1-x0, y1-y0, th)
        return s.poly((x0, y0), (x1, y1), (x1+w, y1), (x0+w, y0))
    def vee(s, x0, x1, y0, y1, th, af=.45, aa=None):   # y0 = apex side
        m = (x0+x1)/2; w = hw(m-x0, y1-y0, th); a = aa or w*af
        for _ in range(4): w = hw(m-a-x0, y1-y0, th); a = aa or w*af
        yi = y1 + (y0-y1)*(m-x0-w)/(m-a-x0)
        return s.poly((x0, y1), (x0+w, y1), (m, yi), (x1-w, y1), (x1, y1), (m+a, y0), (m-a, y0))
def hw(dx, dy, th): return th*math.hypot(dx, dy)/abs(dy)

GL = {}
def g(name, *sb):
    def d(f): GL[name] = (f, sb); return f
    return d
# sidebearing codes: s straight, r round, d diagonal, or number factor of S
# each draw function returns (G, width)

def bowl(z, xs, x1, y0, y1, v, h):        # open to the left, joins stem at xs
    xm, n = xs+(x1-xs)*.5, (y0+y1)/2; xi = xm-v*.12
    o = [joint((xs, y1-J1), (xm, y1))] + pth((xm, y1), ((x1, y1), (x1, n)), ((x1, y0), (xm, y0))) + rev([joint((xs, y0+J1), (xm, y0))])
    i = [joint((xs, y1-J1-J2), (xi, y1-h))] + pth((xi, y1-h), ((x1-v, y1-h), (x1-v, n)), ((x1-v, y0+h), (xi, y0+h))) + rev([joint((xs, y0+J1+J2), (xi, y0+h))])
    e = V*.5
    z.add(pth((xs-e, y1-J1), (xs, y1-J1)) + o + pth((xs, y0+J1), (xs-e, y0+J1), (xs-e, y0+J1+J2), (xs, y0+J1+J2)) + rev(i) + pth((xs, y1-J1-J2), (xs-e, y1-J1-J2), (xs-e, y1-J1)))
def mbowl(*a):
    global FL
    FL = -1; bowl(*a); FL = 1
def arch(z, xs, x1, v=None, tuck=0):
    v = v or V; xm = xs+(x1-xs)*.52; xi = xm-v*.14; T = X+O; e = V*.5
    J1, J2 = globals()['J1'], globals()['J2']
    if tuck: xs -= v*.62; e = v*.1; J1 += L(34, 20)
    o = pth((xs-e, X-J1), (xs, X-J1)) + [joint((xs, X-J1), (xm, T))] + pth((xm, T), ((x1, T), (x1, X*.58)), (x1, 0))
    i = pth((xs-e, X-J1-J2), (xs, X-J1-J2)) + [joint((xs, X-J1-J2), (xi, T-H))] + pth((xi, T-H), ((x1-v, T-H), (x1-v, X*.54)), (x1-v, 0))
    z.band(o, i)
def cee(z, w, y0, y1, v, h, ct, cb, xm=.53):
    def o(d, e):
        m, n = w*xm, (y0+y1)/2
        return pth((w-d, n), ((w-d, y1-e), (m, y1-e)), ((d, y1-e), (d, n)), ((d, y0+e), (m, y0+e)), ((w-d, y0+e), (w-d, n)))
    z.band(cute(cuts(o(0, 0), ct), cb), cute(cuts(o2 := o(v, h), ct), cb))
def ess(z, w, y0, y1, v, h, sp, ct, cb, nar=.035):
    T, B = y1, y0; mid = (T+B)/2+ (T-B)*.012; m = w*.5; w0 = w*nar
    yu, yl = (T+mid)/2+sp*.16, (B+mid)/2-sp*.16
    sl = L(.20, .14); d = w*.17
    a = pth((w-w0, yu), ((w-w0, T), (m, T)), ((w0, T), (w0, yu)))
    a += [((w0, yu), (w0, yu-(yu-mid+sp/2)*.72), (m-d, mid-sp/2+d*sl), (m, mid-sp/2)), ((m, mid-sp/2), (m+d*.8, mid-sp/2-d*.8*sl), (w-v, yl+(mid-sp/2-yl)*.62), (w-v, yl))]
    a += pth((w-v, yl), ((w-v, B+h), (m, B+h)), ((v, B+h), (v, yl)))
    b = pth((w-w0-v, yu), ((w-w0-v, T-h), (m, T-h)), ((w0+v, T-h), (w0+v, yu)))
    b += [((w0+v, yu), (w0+v, yu-(yu-mid-sp/2)*.62), (m-d*.8, mid+sp/2+d*.8*sl), (m, mid+sp/2)), ((m, mid+sp/2), (m+d, mid+sp/2-d*sl), (w, yl+(mid+sp/2-yl)*.72), (w, yl))]
    b += pth((w, yl), ((w, B), (m, B)), ((0, B), (0, yl)))
    z.band(cute(cuts(a, ct), cb), cute(cuts(b, ct), cb))
def dot(z, x, y, r): z.stem(x, y, x+r, y+r, 'tl', r*.999, U(.08, .62, .92))
def DS(): return L(74, 186)

# ---- capitals
@g('A','d','d')
def _():
    w = L(620, 730); z = G().vee(0, w, C, 0, CV*.98, .5); y = L(175, 140); k = (w/2)/C
    z.rect(y*k+CV*.6, y, w-y*k-CV*.6, y+CH*.95); return z, w
def capbowl(z, x1, y0, y1, v=None, h=None, r=.5):
    v, h = v or CV, h or CH; a = CV*.95; n = (y0+y1)/2; xm = max(x1-(y1-y0)*r, a+5)
    z.band(pth((a, y1), (xm, y1), ((x1, y1), (x1, n)), ((x1, y0), (xm, y0)), (a, y0)),
           pth((a, y1-h), (xm, y1-h), ((x1-v, y1-h), (x1-v, n)), ((x1-v, y0+h), (xm, y0+h)), (a, y0+h)))
@g('B','s','r')
def _():
    w = L(520, 625); z = G().stem(0, 0, CV, C); m = 362; h = L(50, 118)
    capbowl(z, w*.945, m-h/2, C, CV*.97, h); capbowl(z, w, 0, m+h/2, CV, h); return z, w
@g('C','r','r')
def _():
    w = L(620, 690); z = G(); cee(z, w, -O, C+O, CV, CH, L(520, 470), L(180, 230)); return z, w*.985
@g('D','s','r')
def _():
    w = L(595, 680); z = G().stem(0, 0, CV, C); capbowl(z, w, 0, C, r=.47); return z, w
def corner(z, w, top, r=None):   # the turned corner: stem bends into the arm
    r = (r or L(165, 215))*U(.2, 1, 1.45); ri = max(r-CV, U(3, 30, 60))
    o = pth((0, 0), (0, C-r), ((0, C), (r, C)), (w, C)); i = pth((CV, 0), (CV, C-CH-ri), ((CV, C-CH), (CV+ri, C-CH)), (w, C-CH))
    if not top: o, i = [[tuple((x, C-y) for x, y in s) for s in p] for p in (o, i)]
    z.band(o, i)
@g('E','s',.6)
def _():
    w = L(470, 560); z = G(); corner(z, w*.97, True); z.stem(CV*.5, 0, w, CH, 'br', CH*.9).rect(CV*.5, 355-CH*.46, w*.90, 355+CH*.46); return z, w
@g('F','s',.45)
def _():
    w = L(455, 540); z = G(); corner(z, w, True); y = L(330, 312); z.rect(CV*.5, y-CH*.47, w*.9, y+CH*.47); return z, w
@g('G','r',.85)
def _():
    w = L(640, 715); z = G(); cb = L(170, 200)
    def o(d, e):
        m, n = w*.52, C/2
        return pth((w-d, n), ((w-d, C+O-e), (m, C+O-e)), ((d, C+O-e), (d, n)), ((d, -O+e), (m, -O+e)), ((w-d, -O+e), (w-d, L(300, 330))), (w-d, L(330, 360)))
    z.band(cuts(o(0, 0), L(525, 480)), cuts(o(CV, CH), L(525, 480)))
    y = L(360, 382); z.stem(w-CV, L(302, 332), w, y, 'tl', 1).rect(w*.54, y-CH, w-CV*.5, y); return z, w
@g('H','s','s')
def _():
    w = L(560, 645); z = G().stem(0, 0, CV, C).stem(w-CV, 0, w, C, 'br').rect(CV*.5, 355-CH/2, w-CV*.5, 355+CH/2); return z, w
@g('I','s','s')
def _(): return G().stem(0, 0, CV, C), CV
@g('J',.3,'s')
def _():
    w = L(440, 535); z = G(); m = w*.47
    o = pth((w, C), (w, 230), ((w, -O), (m, -O)), ((0, -O), (0, 215))); i = pth((w-CV, C), (w-CV, 230), ((w-CV, CH-O), (m, CH-O)), ((CV, CH-O), (CV, 215)))
    z.band(cute(o, L(175, 200)), cute(i, L(175, 200))); return z, w
@g('K','s','d')
def _():
    w = L(560, 680); z = G().stem(0, 0, CV, C); W = hw(w*.7, C*.62, CV*.97); b = CV
    z.poly((b*.9, L(235, 200)), (w-W*1.0-10, C), (w-10, C), (b*.9, L(235, 200)-W*L(.72, .62)))
    x = L(205, 262); W = hw(w*.5, C*.6, CV); y = L(395, 400); z.poly((x, y-60), (x+W*.45, y+L(40, 75)), (w, 0), (w-W, 0)); return z, w
@g('L','s',.25)
def _():
    w = L(435, 520); z = G().stem(0, 0, CV, C); z.stem(CV*.5, 0, w, CH, 'br', CH*.9); return z, w
@g('M','s','s')
def _():
    w = L(700, 830); z = G().stem(0, 0, CV, C).stem(w-CV, 0, w, C, 'br')
    z.vee(CV*L(.3, .28), w-CV*L(.3, .28), L(150, 130), C, CV*.92, .5); z.c.pop(0); z.c.insert(0, G().stem(0, 0, CV, C, 'tl', CV*L(.3, .28)).c[0]); return z, w
@g('N','s','s')
def _():
    w = L(575, 665); z = G().stem(0, 0, CV, C, 'tl', CV*.3).stem(w-CV, 0, w, C, 'br', CV*.3); W = hw(w*.72, C, CV)
    z.poly((CV*.3, C), (CV*.3+W*.86, C), (w-CV*.3, 0), (w-CV*.3-W*.86, 0)); return z, w
@g('O','r','r')
def _():
    w = L(680, 750); return G().ring(0, -O, w, C+O, CV, CH), w
@g('P','s',.35)
def _():
    w = L(510, 610); z = G().stem(0, 0, CV, C); capbowl(z, w, L(290, 245), C); return z, w
@g('Q','r','r')
def _():
    w = L(680, 750); z = G().ring(0, -O, w, C+O, CV, CH); W = hw(200, 220, CV*.95)
    z.poly((w*.55, 205), (w*.55+W, 205), (w+L(5, 25), -35), (w+L(5, 25)-W, -35)); return z, w
@g('R','s',.25)
def _():
    w = L(530, 635); z = G().stem(0, 0, CV, C); b = L(305, 265); capbowl(z, w*.965, b, C); W = hw(170, b, CV)
    z.poly((w*.46, b+CH*.5), (w*.46+W, b+CH*.5), (w, 0), (w-W, 0)); return z, w
@g('S','r','r')
def _():
    w = L(520, 615); z = G(); ess(z, w, -O, C+O, CV, L(50, 124), L(54, 140), L(540, 505), L(160, 190)); return z, w
@g('T',.3,.3)
def _():
    w = L(520, 610); return G().stem(0, C-CH, w, C, 'tl', CH*.9).rect((w-CV)/2, 0, (w+CV)/2, C-CH*.5), w
@g('U','s','s')
def _():
    w = L(565, 645); z = G(); m = w/2
    f = lambda d, e: pth((d, C), (d, 265), ((d, -O+e), (m, -O+e)), ((w-d, -O+e), (w-d, 265)), (w-d, C))
    z.band(f(0, 0), f(CV, CH)); return z, w
@g('V','d','d')
def _():
    w = L(610, 720); return G().vee(0, w, 0, C, CV*.98, .5), w
def dubu(w, h, v):
    z = G(); o = L(26, 50)*h/C; a = w/2+o; return z.vee(0, a, 0, h, v, .5).vee(w-a, w, 0, h, v, .5), w
@g('W','d','d')
def _(): return dubu(L(900, 1080), C, CV*.93)
@g('X','d','d')
def _():
    w = L(590, 705); W = hw(w*.75, C, CV); return G().diag(0, 0, w-W, C, CV).poly((0+12, C), (W+12, C), (w, 0), (w-W, 0)), w
@g('Y','d','d')
def _():
    w = L(580, 700); y = L(290, 265); return G().vee(0, w, y, C, CV*.98, aa=CV/2).rect((w-CV)/2, 0, (w+CV)/2, y+5), w
def zed(w, h, v, hh):
    W = hw(w*.72, h-hh, v)
    return G().rect(0, h-hh, w, h).stem(0, 0, w, hh, 'br', hh*.9).poly((0, hh*.5), (0, hh), (w-W, h-hh), (w-W, h-hh*.5), (w, h-hh*.5), (w, h-hh), (W, hh), (W, hh*.5)), w
@g('Z',.45,.45)
def _(): return zed(L(530, 620), C, CV, CH)

# ---- lowercase
def nw(): return L(440, 535)
@g('a',.6,'s')
def _():
    w = L(425, 515); z = G(); T = X+O; m = w*.5; h = HH; b = L(305, 312)
    o = pth((w, 0), (w, X*.62), ((w, T), (m, T)), ((L(18, 12), T), (L(18, 12), X*.6))); i = pth((w-V, 0), (w-V, X*.62), ((w-V, T-h), (m, T-h)), ((L(18, 12)+V, T-h), (L(18, 12)+V, X*.6)))
    y = L(395, 385); z.band(cute(o, y), cute(i, y)); n = (b-O)/2; xs = w-V; mm = w*.42
    o = pth((w-V*.5, b), (w*.48, b), ((0, b), (0, n)), ((0, -O), (mm, -O))) + [tuple(reversed(joint((xs, L(75, 62)), (mm, -O))))] + pth((xs, L(75, 62)), (w-V*.5, L(75, 62)))
    i = pth((w-V*.5, b-h*.92), (w*.48, b-h*.92), ((V*.97, b-h*.92), (V*.97, n)), ((V*.97, h-O), (mm, h-O))) + [tuple(reversed(joint((xs, L(125, 140)), (mm, h-O))))] + pth((xs, L(125, 140)), (w-V*.5, L(125, 140)))
    z.band(o, i); return z, w
def bw(): return L(480, 565)
@g('b','s','r')
def _():
    w = bw(); z = G().stem(0, 0, V, A); bowl(z, V, w, -O, X+O, V, H); return z, w
@g('p','s','r')
def _():
    w = bw(); z = G().stem(0, D, V, X); bowl(z, V, w, -O, X+O, V, H); return z, w
@g('d','r','s')
def _():
    w = bw(); z = G(); mbowl(z, V, w, -O, X+O, V, H); z.flip(w).stem(w-V, 0, w, A, 'br'); return z, w
@g('q','r','s')
def _():
    w = bw(); z = G(); mbowl(z, V, w, -O, X+O, V, H); z.flip(w).stem(w-V, D, w, X, 'br'); return z, w
@g('a.ss01','r','s')
def _():
    w = bw(); z = G(); mbowl(z, V, w, -O, X+O, V, H); z.flip(w).stem(w-V, 0, w, X, 'br'); return z, w
@g('c','r',.3)
def _():
    w = L(450, 530); z = G(); cee(z, w, -O, X+O, V, H, L(375, 345), L(145, 175)); return z, w*.985
@g('e','r','r')
def _():
    w = L(482, 568); z = G(); n = X/2; h = L(48, 112); bb = L(238, 212); bh = L(45, 92)
    o = pth((w, bb), (w, n+15), ((w, X+O), (w/2, X+O)), ((0, X+O), (0, n)), ((0, -O), (w*.53, -O)), ((w*.98, -O), (w*.98, n)))
    i = pth((w-V, bb), (w-V, n+15), ((w-V, X+O-h), (w/2, X+O-h)), ((V, X+O-h), (V, n)), ((V, h-O), (w*.53, h-O)), ((w*.98-V, h-O), (w*.98-V, n)))
    y = L(135, 148); z.band(cute(o, y), cute(i, y)); z.rect(V*.5, bb, w-V*.5, bb+bh); return z, w
@g('f',.25,.1)
def _():
    w = L(290, 385); x = L(80, 75); r = L(135, 190); z = G()
    z.band(pth((x, 0), (x, A-r), ((x, A), (x+r, A)), (w, A)), pth((x+V, 0), (x+V, A-r), ((x+V, A-H), (x+max(r, V+25), A-H)), (w, A-H))).rect(0, X-H, w*.97, X); return z, w
@g('g','r','s')
def _():
    w = bw(); z = G(); mbowl(z, V, w, 0, X+O, V, H); z.flip(w); m = w*.5; B = D-O
    f = lambda d, e: pth((w-d, X), (w-d, 20), ((w-d, B+e), (m, B+e)), (w*.13, B+e))
    z.band(f(0, 0), f(V, H*.94)); return z, w
@g('h','s','s')
def _():
    w = nw(); z = G().stem(0, 0, V, A); arch(z, V, w); return z, w
def idot(z, x=0):
    d = L(70, 180); dot(z, x+(V-d)/2, L(645, 618), d)
@g('dotlessi','s','s')
def _(): return G().stem(0, 0, V, X), V
@g('i','s','s')
def _():
    z = G().stem(0, 0, V, X); idot(z); return z, V
def jay():
    z = G(); r = L(130, 190); x = L(70, 50); B = D-O
    f = lambda d, e, k: pth((x+V-d, X), (x+V-d, B+r), ((x+V-d, B+e), (x+V-k, B+e)), (-25, B+e))
    return z.band(f(0, 0, r), f(V, H, max(r, V+20))), x
@g('dotlessj',0,'s')
def _(): z, x = jay(); return z, x+V
@g('j',0,'s')
def _(): z, x = jay(); idot(z, x); return z, x+V
@g('k','s','d')
def _():
    w = L(435, 555); z = G().stem(0, 0, V, A); W = hw(w*.7, X*.68, V*.95)
    z.poly((V*.9, L(175, 150)), (w-W-8, X), (w-8, X), (V*.9, L(175, 150)-W*L(.70, .55)))
    x = L(160, 218); W = hw(w*.5, X*.6, V*.98); y = L(292, 290); z.poly((x, y-45), (x+W*.45, y+L(33, 62)), (w, 0), (w-W, 0)); return z, w
def tail(z, x, top, w, r):
    z.band(pth((x, top), (x, r), ((x, 0), (x+r, 0)), (w, 0)), pth((x+V, top), (x+V, r), ((x+V, H), (x+max(r, V+22), H)), (w, H)))
@g('l','s',.25)
def _():
    w = L(165, 262); z = G(); k = L(115, 180); tail(z, 0, A-2*V, w, k); z.stem(0, A-2*V-5, V, A); return z, w
@g('m','s','s')
def _():
    w = L(715, 845); v = L(54, 158); z = G().stem(0, 0, V, X); c = (w+V-v)/2+v/2-V/2+ (V-v)/2
    m = (w-V)/2+V*.5+v*.5; arch(z, V, m, v); n = len(z.c); arch(z, V, m, v, 1); z.map(lambda x, y: (x+(w-m), y), n); return z, w
@g('n','s','s')
def _():
    w = nw(); z = G().stem(0, 0, V, X); arch(z, V, w); return z, w
@g('o','r','r')
def _():
    w = L(495, 580); return G().ring(0, -O, w, X+O, V, H), w
@g('r','s',.1)
def _():
    w = L(275, 360); z = G().stem(0, 0, V, X); T = X+O*.6; xm = L(225, 300); e = V*.5
    z.band(pth((e, X-J1-10), (V, X-J1-10)) + [joint((V, X-J1-10), (xm, T))] + pth((xm, T), (w, T)), pth((e, X-J1-J2-25), (V, X-J1-J2-25)) + [joint((V, X-J1-J2-25), (xm, T-H))] + pth((xm, T-H), (w, T-H))); return z, w
@g('s','r','r')
def _():
    w = L(415, 500); z = G(); ess(z, w, -O, X+O, V, L(47, 108), L(50, 116), L(395, 385), L(125, 135)); return z, w
@g('t',.25,.25)
def _():
    w = L(300, 385); x = L(85, 75); T = X+L(135, 125); z = G(); tail(z, x, T-2*V, w, L(120, 185)); z.stem(x, T-2*V-5, x+V, T).rect(0, X-H, w*.97, X); return z, w
@g('u','s','s')
def _():
    w = nw(); z = G().stem(0, 0, V, X); arch(z, V, w); return z.rot(w, X), w
@g('v','d','d')
def _():
    w = L(480, 590); return G().vee(0, w, 0, X, V*.97, .5), w
@g('w','d','d')
def _(): return dubu(L(715, 890), X, V*.91)
@g('x','d','d')
def _():
    w = L(465, 580); W = hw(w*.72, X, V); return G().diag(0, 0, w-W, X, V).poly((8, X), (W+8, X), (w, 0), (w-W, 0)), w
@g('y','d','d')
def _():
    w = L(480, 590); z = G().vee(0, w, 0, X, V*.97, .5); m = w/2; W = hw(m, X, V*.97); k = (w-W-(m-W/2))/X
    z.poly((w-W, X), (w, X), (w+k*(D-X), D), (w-W+k*(D-X), D)); return z, w
@g('z',.45,.45)
def _(): return zed(L(420, 505), X, V, H)

# ---- figures (tabular)
FW = lambda: L(560, 630)
def fig(z, w): a = (FW()-w)/2; z.map(lambda x, y: (x+a, y)); return z, FW()
@g('zero')
def _(): w = L(465, 565); return fig(G().ring(0, -O, w, C+O, CV*.97, CH), w)
@g('one')
def _():
    w = L(380, 500); x = w*.5-CV*.38; z = G().rect(0, 0, w, CH).rect(x, CH*.5, x+CV*.96, C); b = L(150, 165)
    z.poly((x+CV*.5, C), (x+CV*.5, C-L(66, 150)), (x-b, C-L(66, 150)-L(92, 70)), (x-b, C-L(92, 88))); return fig(z, w)
@g('two')
def _():
    w = L(440, 545); z = G(); yu = L(510, 500); v = CV*.97
    def f(d, e, ex):
        E = (ex, CH); dx, dy = (w*.55, (yu-CH)*.56)
        return pth((d, yu), ((d, C+O-e), (w*.49, C+O-e)), ((w*.97-d, C+O-e), (w*.97-d, yu)), ((w*.97-d, yu-L(135, 110)), (E[0]+dx*.78, E[1]+dy*.78), E), (ex, CH*.5))
    c = L(515, 490); z.band(cuts(f(0, 0, v*1.38), c), cuts(f(v, CH, 0), c)).stem(0, 0, w, CH, 'br'); return fig(z, w)
@g('three')
def _():
    w = L(445, 550); z = G(); h = L(49, 112); m = 365; v = CV*.96; T = C+O; xl = w*.3; x0 = w*.03
    def f(d, e, y1, y0, r, x):
        n = (y1+y0)/2; return pth((x+d, n), ((x+d, y1-e), (w*.48, y1-e)), ((r-d, y1-e), (r-d, n)), ((r-d, y0+e), (w*.5, y0+e)), (xl, y0+e))
    c = L(545, 520); z.band(cuts(f(0, 0, T, m-h/2, w*.955, x0), c), cuts(f(v, h, T, m-h/2, w*.955, x0), c)); k = len(z.c)
    global FL
    FL = -1; S2 = m+h/2; fl = lambda s: [tuple((x, S2-O-y) for x, y in sg) for sg in s]
    c = S2-O-L(160, 185); z.band(fl(cuts(f(0, 0, S2, -O, w, 0), c)), fl(cuts(f(v, h, S2, -O, w, 0), c))); FL = 1; return fig(z, w)
@g('four')
def _():
    w = L(490, 595); z = G(); y = L(150, 130); x = w-L(95, 88)-CV*.96; W = hw(x, C-y, CV*.9)
    z.rect(x, 0, x+CV*.96, C).rect(0, y, w, y+CH).poly((0, y+CH*.9), (x+CV*.5-W*.45, C), (x+CV*.5, C), (x+CV*.5, C-W*.1), (W*.94, y+CH*.9), (W*.94, y+CH*.5), (0, y+CH*.5)); return fig(z, w)
@g('five')
def _():
    w = L(445, 550); z = G(); v = CV*.96; h = L(49, 122); T = L(440, 455); n = (T-O)/2; x = L(32, 22)
    f = lambda d, e: pth((x+v*.5, T-e), (w*.47, T-e), ((w-d, T-e), (w-d, n)), ((w-d, -O+e), (w*.48, -O+e)), ((d, -O+e), (d, n)))
    c = L(150, 175); z.band(cute(f(0, 0), c), cute(f(v, h), c)).stem(x, T-h, x+v*.94, C, 'tl', v*.8).rect(x+v*.8, C-CH, w*.94, C); return fig(z, w)
def six():
    w = L(465, 565); z = G(); v = CV*.97; h = L(50, 122); T = L(440, 452); z.ring(0, -O, w, T, v, h); n = (T-O)/2
    f = lambda d, e: pth((w*.97-d, n+210), ((w*.97-d, C+O-e), (w*.53, C+O-e)), ((d, C+O-e), (d, L(350, 340))), (d, n))
    c = L(545, 530); z.band(cuts(f(0, 0), c), cuts(f(v, h), c)); return z, w
@g('six')
def _(): return fig(*six())
@g('nine')
def _(): z, w = six(); return fig(z.rot(w, C), w)
@g('seven')
def _():
    w = L(440, 540); W = hw(w*.55, C-CH, CV); return fig(G().stem(0, C-CH, w, C, 'tl', CH*.9).poly((w-W, C-CH), (w-W, C-CH*.5), (w, C-CH*.5), (w, C-CH), (w*.2+W, 0), (w*.2, 0)), w)
@g('eight')
def _():
    w = L(465, 570); h = L(49, 112); m = 368; a = w*.035; return fig(G().ring(a, m-h/2, w-a, C+O, CV*.95, h).ring(0, -O, w, m+h/2, CV*.97, h), w)

# ---- punctuation and symbols
@g('period',.7,.7)
def _(): z = G(); dot(z, 0, 0, DS()); return z, DS()
def com(z, x, y):
    d = DS(); z.add(pth((x, y+d*.38), ((x, y+d), (x+d*.62, y+d)), (x+d, y+d), (x+d, y+d*.2), (x+d*.45, y-d*.75), (x+d*.02, y-d*.75), (x+d*.3, y), (x, y), (x, y+d*.38)))
@g('comma',.7,.7)
def _(): z = G(); com(z, 0, 0); return z, DS()
@g('colon',.7,.7)
def _(): z = G(); dot(z, 0, 0, DS()); dot(z, 0, X-DS(), DS()); return z, DS()
@g('semicolon',.7,.7)
def _(): z = G(); com(z, 0, 0); dot(z, 0, X-DS(), DS()); return z, DS()
@g('periodcentered',.7,.7)
def _(): z = G(); dot(z, 0, 300-DS()/2, DS()); return z, DS()
@g('bullet',.8,.8)
def _(): d = L(170, 250); z = G(); dot(z, 0, 350-d/2, d); return z, d
@g('ellipsis',.7,.7)
def _():
    z = G(); d = DS(); k = d+L(130, 90); [dot(z, k*i, 0, d) for i in range(3)]; return z, 2*k+d
def ex(z, flip=0):
    d = DS(); dot(z, 0, 0, d); x = (d-CV*1.1)/2; z.poly((x, C), (x+CV*1.1, C), (x+CV*.96, d+L(70, 52)), (x+CV*.14, d+L(70, 52))); return z, d
@g('exclam',.8,.8)
def _(): return ex(G())
@g('exclamdown',.8,.8)
def _(): z, w = ex(G()); return z.rot(w, X), w
def ques():
    w = L(400, 500); z = G(); yu = 520; v = CV*.96; d = DS(); xs = w*.47-v/2; e = d+L(70, 52)
    f = lambda a, b, x, y: pth((a, yu), ((a, C+O-b), (w*.49, C+O-b)), ((w-a, C+O-b), (w-a, yu-5)), ((w-a, yu-L(125, 105)-(0 if a else 25)), (x, e+(y-e)*1.0+L(40, 20)*(1 if a else 1.5)), (x, e+5)), (x, e))
    c = L(520, 500); z.band(cuts(f(0, 0, xs+v, 300), c), cuts(f(v, CH, xs, 300), c)); dot(z, w*.47-d/2, 0, d); return z, w
@g('question',.5,.5)
def _(): return ques()
@g('questiondown',.5,.5)
def _(): z, w = ques(); return z.rot(w, X), w
def bar(w, y, h=None): h = h or H*.96; return G().rect(0, y-h/2, w, y+h/2), w
@g('hyphen',.6,.6)
def _(): return bar(L(260, 300), 270)
@g('endash',.5,.5)
def _(): return bar(500, 270)
@g('emdash',.5,.5)
def _(): return bar(880, 270)
@g('underscore',0,0)
def _(): return bar(520, -110)
@g('bar','s','s')
def _(): return G().rect(0, -160, V*.9, 820), V*.9
@g('slash',.2,.2)
def _(): w = L(370, 470); return G().diag(0, -90, w-hw(w*.8, 880, V*.92), 790, V*.92), w
@g('backslash',.2,.2)
def _(): z, w = GL['slash'][0](); return z.flip(w), w
def par():
    w = L(200, 275); z = G(); n = 330
    f = lambda d: pth((w, 820), ((d, n+300), (d, n+170), (d, n)), ((d, n-170), (d, n-300), (w, -160)))
    f = lambda d, e: [((w-e, 820), (d+L(55, 50), 680), (d, 510), (d, n)), ((d, n), (d, 150), (d+L(55, 50), -20), (w-e, -160))]
    z.band(f(0, V*.98), f(V*.98, 0)); return z, w
@g('parenleft',.7,.35)
def _(): return par()
@g('parenright',.35,.7)
def _(): z, w = par(); return z.flip(w), w
def brk(): w = L(185, 265); return G().rect(0, -160, V*.95, 820).rect(0, 820-H*.9, w, 820).stem(0, -160, V*.95, 0, 'tl', 1).rect(0, -160, w, H*.9-160), w
@g('bracketleft','s',.4)
def _(): return brk()
@g('bracketright',.4,'s')
def _(): z, w = brk(); return z.flip(w), w
def brc():
    w = L(250, 340); z = G(); x = L(75, 70); v = V*.92; h = H*.9; r = L(95, 150); n = 330
    o = pth((w, 820), (x+r, 820), ((x, 820), (x, 820-r)), (x, n+70), ((x, n+h*.5), (0, n+h*.5)), (0, n-h*.5), ((x, n-h*.5), (x, n-70)), (x, r-160), ((x, -160), (x+r, -160)), (w, -160))
    k = max(r, v+20); i = pth((w, 820-h), (x+k, 820-h), ((x+v, 820-h), (x+v, 820-r)), (x+v, n+60), ((x+v, n+20), (x+v*.72, n)), ((x+v, n-20), (x+v, n-60)), (x+v, r-160), ((x+v, h-160), (x+k, h-160)), (w, h-160))
    return z.band(o, i), w
@g('braceleft',.4,.4)
def _(): return brc()
@g('braceright',.4,.4)
def _(): z, w = brc(); return z.flip(w), w
def tick(z, x): v = V*.98; z.poly((x, C), (x+v, C), (x+v*.86, 470), (x+v*.14, 470))
@g('quotesingle',.7,.7)
def _(): z = G(); tick(z, 0); return z, V*.98
@g('quotedbl',.7,.7)
def _(): z = G(); k = V+L(70, 50); tick(z, 0); tick(z, k); return z, k+V*.98
def quo(n, y, r=False, low=False):
    z = G(); d = DS(); k = d+L(52, 40)
    for i in range(n): com(z, i*k, y)
    w = (n-1)*k+d
    return (z.rot(w, 2*y+d*.25) if r else z), w
for nm, n, y, r in (('quoteright',1,0,0),('quotedblright',2,0,0),('quoteleft',1,0,1),('quotedblleft',2,0,1),('quotesinglbase',1,1,0),('quotedblbase',2,1,0)):
    g(nm,.6,.6)(lambda n=n, y=y, r=r: quo(n, 0 if y else C-DS(), r))
def guil(n):
    z = G(); w = L(155, 205); k = w*L(1.05, 1.08)
    for i in range(n):
        x = i*k; W = hw(w*.7, 170, V*L(.9, .56)); z.poly((x, 270), (x+w-W, 450), (x+w, 450), (x+W, 270), (x+w, 90), (x+w-W, 90))
    return z, (n-1)*k+w
for nm, n, f in (('guilsinglleft',1,0),('guillemotleft',2,0),('guilsinglright',1,1),('guillemotright',2,1)):
    def _(n=n, f=f):
        z, w = guil(n); return (z.flip(w) if f else z), w
    g(nm,.5,.5)(_)
MW = lambda: L(470, 510)
MY = 345
def cen(z, w): a = (FW()-w)/2; z.map(lambda x, y: (x+a, y)); return z, FW()
@g('plus')
def _(): w = MW(); h = H*.95; return cen(G().rect(0, MY-h/2, w, MY+h/2).rect((w-h)/2, MY-w/2, (w+h)/2, MY+w/2), w)
@g('minus')
def _(): return cen(*bar(MW(), MY))
@g('equal')
def _(): w = MW(); h = H*.92; k = L(75, 105); return cen(G().rect(0, MY+k-h/2, w, MY+k+h/2).rect(0, MY-k-h/2, w, MY-k+h/2), w)
def turn(z, cx, cy, a):
    c, s = math.cos(a), math.sin(a); return z.map(lambda x, y: (cx+(x-cx)*c-(y-cy)*s, cy+(x-cx)*s+(y-cy)*c))
@g('multiply')
def _(): w = MW(); z, _w = GL['plus'][0](); return turn(z, FW()/2, MY, math.pi/4), FW()
@g('divide')
def _():
    z, w = bar(MW(), MY); d = DS()*.85; dot(z, w/2-d/2, MY+L(95, 92), d); dot(z, w/2-d/2, MY-L(95, 92)-d, d); return cen(z, w)
def lt():
    w = MW(); z = G(); h = L(52, 128); return z.poly((0, MY-h*.5), (0, MY+h*.5), (w, MY+w*.46), (w, MY+w*.46-h*1.1), (w*L(.16, .40), MY), (w, MY-w*.46+h*1.1), (w, MY-w*.46)), w
@g('less')
def _(): return cen(*lt())
@g('greater')
def _(): z, w = lt(); return cen(z.flip(w), w)
@g('plusminus')
def _(): z, w = GL['plus'][0](); z.map(lambda x, y: (x, y+40)); m = MW(); a = (w-m)/2; return z.rect(a, 0, a+m, H*.95), w
@g('asciitilde')
def _():
    w = MW(); h = L(50, 120); a = L(85, 70); q0 = lambda y: [((0, y-a*.4), (w*.12, y+a), (w*.28, y+a*.9), (w*.5, y)), ((w*.5, y), (w*.72, y-a*.9), (w*.88, y-a), (w, y+a*.4))]
    return cen(G().band(q0(MY+h/2), q0(MY-h/2)), w)
@g('asciicircum')
def _(): w = L(420, 480); return cen(G().vee(0, w, C, 400, V*.9, .5), w)
@g('numbersign')
def _():
    w = L(560, 660); z = G(); v = V*L(.9, .68); h = H*L(.9, .72)
    for x in (w*.14, w*.55): z.diag(x, 0, x+80, C, v)
    for y in (210, 470): z.rect(0, y-h/2, w, y+h/2)
    return z, w
GL['numbersign'] = (GL['numbersign'][0], (.4,.4))
@g('percent',.5,.5)
def _():
    w = L(760, 950); r = L(280, 372); z = G(); v, h = L(50, 122), L(45, 92); z.ring(0, C+O-L(330, 372), r, C+O, v, h).ring(w-r, -O, w, L(330, 372)-O, v, h); W = hw(w*.45, C, L(48, 100)); return z.diag(w*.29-W*.2, 0, w*.71-W*.8, C, L(48, 100)), w
@g('degree',.5,.5)
def _(): r = L(240, 320); return G().ring(0, C+O-r, r, C+O, L(46, 96), L(44, 86)), r
@g('asterisk',.4,.4)
def _():
    w = L(330, 410); z = G(); v = L(46, 104); cx, cy = w/2, 545
    for i in range(3):
        y = G().rect(cx-v/2, cy-w*.52, cx+v/2, cy+w*.52); z.c += turn(y, cx, cy, i*math.pi/3).c
    return z, w
@g('ampersand',.5,.2)
def _():     # built from E and t, its two source letters
    w = L(590, 700); z = G(); h = L(49, 112); m = 372; v = CV*.96; T = C+O; r = w*.74; e = L(440, 530)
    def f(d, k, y1, y0, l, c): n = (y1+y0)/2; return pth((e*1.0-d+l, n), ((e-d+l, y1-k), (e*.52, y1-k)), ((l+d, y1-k), (l+d, n)), ((l+d, y0+k), (e*.55, y0+k)), (w*.6, y0+k))
    c = L(545, 530); z.band(cuts(f(0, 0, T, m-h/2, w*.04, 0), c), cuts(f(v, h, T, m-h/2, w*.04, 0), c))
    U = m+h/2; x = w-L(85, 70)-v
    p = lambda d, k: pth((w*.6, U-k), (e*.55, U-k), ((d, U-k), (d, (U-O)/2)), ((d, -O+k), ((x+v)*.5, -O+k)), ((x+v-d, -O+k), (x+v-d, 200)), (x+v-d, L(510, 500)))
    return z.band(p(0, 0), p(v, h)).rect(w*.55, m-h/2, w, m+h/2), w
@g('at',.5,.5)
def _():
    w = L(840, 960); v, h = L(46, 92), L(42, 80); z = G(); y0, y1 = -150, C+O; n = 290; a, b = w*.28, w*.72
    f = lambda d, e: pth((w*.72, y0+e), (w*.52, y0+e), ((d, y0+e), (d, n)), ((d, y1-e), (w*.5, y1-e)), ((w-d, y1-e), (w-d, n+20)), ((w-d, 90+(e or 0)), (b+v+L(55, 35), 90+e)), ((b+(0 if d else v)*0+(v if d else 0), 90+e), (b+(v if d else 0), 90+e+L(70, 90))), (b+(v if d else 0), 250)) 
    z.band(f(0, 0), f(v, h)); z.ring(a-w*.02, 90, b+v*.5, 480, v, h).rect(b, 190, b+v, 480); return z, w
@g('dollar')
def _(): z, w = GL['S'][0](); z.map(lambda x, y: (x*L(.9, .93), y)); w *= L(.9, .93); v = CV*L(.9, .62); return cen(z.rect((w-v)/2, C-5, (w+v)/2, C+95).rect((w-v)/2, -95, (w+v)/2, 5), w)
@g('cent')
def _(): z, w = GL['c'][0](); z.map(lambda x, y: (x, y+90)); v = V*L(.9, .68); return cen(z.rect(w*.53-v/2, X+90, w*.53+v/2, X+190).rect(w*.53-v/2, -10, w*.53+v/2, 90), w)
@g('Euro')
def _():
    w = L(560, 640); z = G(); W = w-L(60, 50); cee(z, W, -O, C+O, CV*.96, L(50, 120), L(530, 500), L(170, 200)); z.map(lambda x, y: (x+w-W, y)); h = L(45, 82); k = L(62, 68)
    return cen(z.rect(0, 350+k-h/2, w*.72, 350+k+h/2).rect(0, 350-k-h/2, w*.68, 350-k+h/2), w)
@g('sterling')
def _():
    w = L(450, 555); x = L(85, 75); z = G(); v = CV*.96
    f = lambda d, e: pth((w*.97-d, 500), ((w*.97-d, C+O-e), (x+(w-x)*.5, C+O-e)), ((x+d, C+O-e), (x+d, 480)), (x+d, CH*.5))
    c = L(545, 520); return cen(z.band(cuts(f(0, 0), c), cuts(f(v, CH), c)).stem(0, 0, w, CH, 'br').rect(0, 330-H*.45, w*.8, 330+H*.45), w)
@g('yen')
def _():
    w = L(520, 620); h = L(44, 78); z = G().vee(0, w, 300, C, CV*.94, aa=CV/2).rect((w-CV)/2, 0, (w+CV)/2, 305); k = w*.13
    return cen(z.rect(k, 265-h/2, w-k, 265+h/2).rect(k, 130-h/2, w-k, 130+h/2), w)
def circ(s, w=L(0, 0)):
    w = 740; h = L(42, 66); z = G().ring(0, -O, w, C+O, h*1.1, h)
    a, W = GL[s][0](); k = .52; n = len(z.c); z.c += a.map(lambda x, y: (x*k+(w-W*k)/2, y*k+350-C*k/2)).c; return z, w
@g('copyright',.5,.5)
def _(): return circ('C')
@g('registered',.5,.5)
def _(): return circ('R')
@g('trademark',.4,.5)
def _():
    k = .46; z, w = GL['T'][0](); m, W = GL['M'][0](); m.map(lambda x, y: (x+w+60, y)); z.c += m.c; z.map(lambda x, y: (x*k, y*k+C*(1-k))); return z, (w+60+W)*k
def arr(a):
    w = L(700, 800); z = G(); y = 350; h = H; r = L(215, 260); W = hw(r, r, V*.94)
    z.rect(0, y-h/2, w-W*.6, y+h/2).poly((w, y), (w-r, y+r), (w-r-W, y+r), (w-W, y), (w-r-W, y-r), (w-r, y-r)); return turn(z, w/2, y, a), w
for nm, a in (('arrowright', 0), ('arrowup', .5), ('arrowleft', 1), ('arrowdown', 1.5), ('arrowupright', .25), ('arrowdownright', -.25)): g(nm,.5,.5)(lambda a=a: arr(a*math.pi))

def trend(a):
    o = t; setm(o+.16); z, w = arr(a); setm(o); k = .82; return z.map(lambda x, y: ((x-w/2)*k+FW()/2, (y-350)*k+MY)), FW()
g('plus.trend')(lambda: trend(math.pi/4)); g('minus.trend')(lambda: trend(-math.pi/4))
@g('check',.5,.5)
def _():
    w = L(600, 680); z = G(); h = V*1.0; q_ = 1.15; x = w*.36; return z.poly((0, 300), (x, 40), (w, 620), (w-h*1.25, 620+h*.1), (x, 40+h*1.75), (h*.62, 300+h*.72)), w
@g('block',.5,.5)
def _(): return G().stem(0, 0, 640, 640), 640

# ---- letters without a Unicode decomposition
@g('Oslash','r','r')
def _(): z, w = GL['O'][0](); return z.diag(w*.10, -45, w*.90-hw(w*.7, 790, CV*.7), C+45, CV*.7), w
@g('oslash','r','r')
def _(): z, w = GL['o'][0](); return z.diag(w*.06, -42, w*.94-hw(w*.7, 600, V*.65), X+42, V*.65), w
@g('AE','d',.6)
def _():
    w = L(860, 1010); x = w*.5; z = G().rect(x, 0, x+CV, C).rect(x, C-CH, w, C).stem(x, 0, w, CH, 'br').rect(x, 355-CH*.46, w*.95, 355+CH*.46); W = hw(x*.75, C, CV)
    return z.poly((0, 0), (x-W*.35, C), (x+CV*.5, C), (x+CV*.5, C-CH*.8), (W, 0)).rect(x*.35+W*.1, L(160, 130), x+5, L(160, 130)+CH*.95), w
@g('OE','r',.6)
def _():
    w = L(940, 1080); x = w*.52; z = G().rect(x, 0, x+CV, C).rect(x, C-CH, w, C).stem(x, 0, w, CH, 'br').rect(x, 355-CH*.46, w*.95, 355+CH*.46)
    f = lambda d, e: pth((x+5, C-e), (w*.35, C-e), ((d, C-e), (d, 350)), ((d, e), (w*.35, e)), (x+5, e)); return z.band(f(0, 0), f(CV, CH)), w
def lig(a, over):
    z, w = GL[a][0](); e, W = GL['e'][0](); k = w-V*over; e.map(lambda x, y: (x+k, y)); z.c += e.c; return z, k+W
@g('ae',.6,'r')
def _(): return lig('a', .97)
@g('oe','r','r')
def _(): return lig('o', .92)
@g('germandbls','s','r')
def _():
    w = L(480, 580); z = G(); h = L(48, 108); m = 395; x = w*.94
    o = pth((0, 0), (0, 540), ((0, A), (w*.48, A)), ((x, A), (x, 572)), ((x, m-h/2), (w*.56, m-h/2)), (w*.4, m-h/2)); i = pth((V, 0), (V, 540), ((V, A-h), (w*.48, A-h)), ((x-V, A-h), (x-V, 572)), ((x-V, m+h/2), (w*.56, m+h/2)), (w*.4, m+h/2)); z.band(o, i)
    U = m+h/2; f = lambda d, e: pth((w*.4, U-e), (w*.5, U-e), ((w-d, U-e), (w-d, U/2)), ((w-d, e), (w*.5, e)), (w*.38, e)); return z.band(f(0, 0), f(V, h)), w
def over(b, x0, x1, y, h=None):
    def _():
        z, w = GL[b][0](); k = h or H*.85; return z.rect(x0(w), y-k/2, x1(w), y+k/2), w
    return _
g('Eth',.3,'r')(over('D', lambda w: -60, lambda w: w*.48, 355)); g('hbar',.4,'s')(over('h', lambda w: -65, lambda w: V+L(120, 90), 625)); g('dcroat','r',.3)(over('d', lambda w: w-V-L(130, 110), lambda w: w+60, 625))
@g('eth','r','r')
def _():
    w = L(495, 580); z = G().ring(0, -O, w, 480, V, H); f = lambda d: [((w*.3, A-d*.7), (w*.6, A-d*.9), (w-d, 560), (w-d, 235))]
    return z.band(f(0), f(V)).poly((w*.25, 560), (w*.25, 560+H*.95), (w*.86, 690+H*.8), (w*.86, 690)), w
@g('Thorn','s',.5)
def _(): w = L(510, 605); z = G().stem(0, 0, CV, C); capbowl(z, w, 130, 560, h=CH*.95); return z, w
@g('thorn','s','r')
def _(): w = bw(); z = G().stem(0, D, V, A); bowl(z, V, w, -O, X+O, V, H); return z, w
def slashl(b, v, y):
    def _():
        z, w = GL[b][0](); e = L(75, 65); h = H*1.15; return z.poly((-e, y-50-h/2), (-e, y-50+h/2), (v()+e, y+60+h/2), (v()+e, y+60-h/2)), w
    return _
g('Lslash',.7,.25)(slashl('L', lambda: CV, 340)); g('lslash',.7,.3)(slashl('l', lambda: V, 390))

g('Dcroat',.3,'r')(GL['Eth'][0])
g('Hbar',.4,.4)(over('H', lambda w: -65, lambda w: w+65, 560)); g('Tbar',.3,.3)(over('T', lambda w: w*.2, lambda w: w*.8, 330)); g('tbar',.25,.25)(over('t', lambda w: 0, lambda w: w*.9, 275))
@g('section','r','r')
def _():
    w = L(430, 510); z = G(); h = L(44, 84); v = V*L(.95, .8); top = C+O; bot = -100; q3 = (top-bot)/3
    for y in (bot, bot+q3): ess(z, w, y, y+2*q3, v, h, h*1.04, y+2*q3-h-L(52, 38), y+h+L(52, 38), 0)
    return z, w
@g('mu','s','s')
def _(): z, w = GL['u'][0](); return z.rect(0, D, V, 200), w
@g('logicalnot')
def _(): w = MW(); h = H*.95; return cen(G().rect(0, MY, w, MY+h).rect(w-h, MY-150, w, MY+h), w)
@g('brokenbar','s','s')
def _(): return G().rect(0, -160, V*.9, 265).rect(0, 395, V*.9, 820), V*.9
def small(n, y=0, k=.58):
    o = t; setm(o+.2); z, w = GL[n][0](); setm(o); return z.map(lambda x, q_: (x*k, q_*k+y)), w*k
def supf(n, y): return lambda: small(n, y)
NUM = ['zero','one','two','three','four','five','six','seven','eight','nine']
for i, n in enumerate(NUM): g(n+'superior',.1,.1)(supf(n, C*.42)); g(n+'inferior',.1,.1)(supf(n, -110))
g('ordfeminine',.5,.5)(lambda: small('a', 335)); g('ordmasculine',.5,.5)(lambda: small('o', 335))
def frac(a, b):
    def _():
        z, w = small(a, C*.42); y, W = small(b, 0); f = L(140, 160); th = L(48, 104); k = w+f-L(20, 0)
        z.diag(w-L(40, 50), 0, w+f+L(40, 50)-hw(f+60, C, th), C, th); z.c += y.map(lambda x, q_: (x+k, q_)).c; return z, k+W
    return _
g('onehalf',.3,.3)(frac('one', 'two')); g('onequarter',.3,.3)(frac('one', 'four')); g('threequarters',.3,.3)(frac('three', 'four'))

# ---- accents, drawn centred on x=0, sitting just above y=0
def mk(n):
    z = G(); v = L(50, 124); h = L(46, 100); e = L(118, 158)
    if n == 'acute': z.poly((-e*.5, 0), (e*.02, L(140, 130)), (e*.02+v*1.25, L(140, 130)), (-e*.5+v*.95, 0))
    if n == 'grave': mk2 = mk('acute'); return mk2.flip(0)
    if n in ('circumflex', 'caron'): z.vee(-e-v*.15, e+v*.15, L(135, 130), 0, v*.86, .5)
    if n == 'caron': z.map(lambda x, y: (x, L(135, 130)-y))._fix()
    if n == 'dieresis': d = L(66, 142); k = L(52, 20); dot(z, -k-d, 0, d); dot(z, k, 0, d)
    if n == 'dotaccent': d = L(70, 168); dot(z, -d/2, 0, d)
    if n == 'macron': z.rect(-e*1.1, L(40, 15), e*1.1, L(40, 15)+h*.95)
    if n == 'ring': r = L(95, 118); z.ring(-r, -5, r, 2*r-5-L(10, 22), L(42, 74), L(40, 64))
    if n == 'breve': f = lambda d, k: pth((-e+d, 130), ((-e+d, k), (0, k)), ((e-d, k), (e-d, 130))); z.band(f(0, 0), f(v*.8, h*.9))
    if n == 'tilde':
        E = e*1.2; a = 42; f = lambda y: [((-E, y-a*.6), (-E*.6, y+a*1.5), (-E*.3, y+a), (0, y)), ((0, y), (E*.3, y-a), (E*.6, y-a*1.5), (E, y+a*.6))]; z.band(f(30+h*.95), f(30))
    if n == 'hungarumlaut':
        for s in (-L(62, 92), L(62, 92)): y = mk('acute'); z.c += y.map(lambda x, q_: (x*.85+s, q_)).c
    if n == 'cedilla': z.poly((-v*.1, 15), (v*.62, 15), (v*.62, -40), (-v*.1, -40)).band(pth((-v*.1, -40), (20, -40), ((e*.95, -40), (e*.95, -115)), ((e*.95, -200), (10, -200)), (-e*.75, -200)), pth((-v*.1, -40-h*.5), (10, -40-h*.5), ((e*.95-v*.9, -40-h*.5), (e*.95-v*.9, -118)), ((e*.95-v*.9, -200+h*.75), (5, -200+h*.75)), (-e*.75, -200+h*.75)))
    if n == 'ogonek': z.band([((v*.5, 12), (-e*.9, -60), (-e*.9, -200), (e*.35, -200))]+pth((e*.35, -200), (e*.8, -200)), [((v*1.2, 12), (-e*.9+v*1.35, -60), (-e*.9+v*1.35, -200+h*.8), (e*.4, -200+h*.8))]+pth((e*.4, -200+h*.8), (e*.8, -200+h*.8)))
    if n == 'commaaccent': com(z, 0, -125); z.map(lambda x, y: ((x-DS()/2)*.8, (y+125)*.8-L(125, 190)))
    return z
MARKS = {0x300:'grave',0x301:'acute',0x302:'circumflex',0x303:'tilde',0x304:'macron',0x306:'breve',0x307:'dotaccent',0x308:'dieresis',0x30A:'ring',0x30B:'hungarumlaut',0x30C:'caron',0x326:'commaaccent',0x327:'cedilla',0x328:'ogonek'}
SPC = {'grave':0x60,'acute':0xB4,'circumflex':0x2C6,'tilde':0x2DC,'macron':0xAF,'breve':0x2D8,'dotaccent':0x2D9,'dieresis':0xA8,'ring':0x2DA,'hungarumlaut':0x2DD,'caron':0x2C7,'cedilla':0xB8,'ogonek':0x2DB}
AG = {v: k for k, v in reversed(list(UV2AGL.items()))}
EXTRA = {'dotlessj':0x237,'arrowupright':0x2197,'arrowdownright':0x2198,'check':0x2713,'block':0x25A0,'Euro':0x20AC,'minus':0x2212,'periodcentered':0xB7,'hyphen':0x2D,'bar':0x7C,'mu':0xB5,'brokenbar':0xA6,'ordfeminine':0xAA,'ordmasculine':0xBA,**{n+'inferior':0x2080+i for i, n in enumerate(NUM)},**{n+'superior':u for n, u in zip(NUM, [0x2070,0xB9,0xB2,0xB3]+list(range(0x2074,0x207A)))}}

KERN1 = {'A':'A','T':'T','V':'V W','Y':'Y','L':'L','P':'P','F':'F','K':'K X','R':'R','O':'O D Q','r':'r','f':'f','v':'v w y','k':'k x','o':'o b p e','t':'t','quote':'quoteright quotedblright quoteleft quotedblleft quotesingle quotedbl','dot':'period comma ellipsis','dash':'hyphen endash','h':'h m n','c':'c'}
KERN2 = {'A':'A','T':'T','V':'V W','Y':'Y','O':'O C G Q','o':'o c e d q g oe','a':'a','v':'v w y','x':'x','n':'m n p r dotlessi','u':'u','s':'s','t':'t f','quote':'quoteright quotedblright quoteleft quotedblleft quotesingle quotedbl','dot':'period comma ellipsis','dash':'hyphen endash','J':'J','z':'z','X':'X'}
PAIRS = """A T -62|A V -48|A Y -62|A O -14|A v -24|A quote -60|A t -12|T A -62|T o -72|T a -66|T s -66|T n -50|T u -50|T v -48|T x -48|T z -52|T dot -72|T dash -62|T O -14|T J -60|V A -48|V o -32|V a -32|V s -26|V n -18|V u -18|V dot -66|V dash -28|V O -12|V J -42|Y A -62|Y o -58|Y a -54|Y s -50|Y n -38|Y u -38|Y v -24|Y dot -74|Y dash -54|Y O -22|Y J -56|L T -76|L V -58|L Y -76|L O -24|L v -40|L quote -90|P A -52|P dot -92|P o -12|P a -12|P dash -18|P J -60|F A -44|F dot -74|F o -16|F a -20|F J -60|K O -26|K o -22|K v -28|R T -14|R V -10|R Y -18|R o -8|O A -14|O T -14|O V -12|O Y -24|O X -18|O dot -18|r dot -62|r o -12|r a -12|r dash -28|r v 8|r t 6|f dot -42|f o -12|f a -8|f quote 24|v dot -48|v o -10|v a -10|k o -18|o v -10|o x -12|o T -70|o V -32|o Y -56|o quote -18|v T -48|n T -40|c T -56|quote A -60|quote o -24|quote dot -60|dot quote -60|dot T -64|dot V -58|dot Y -64|dot v -40|dash T -62|dash V -28|dash Y -54|dash A -10|h T -50|h Y -36|h quote -18|k T -44|t T -28"""

def sbv(c): return {'s': S, 'r': R, 'd': DG}.get(c, None) if isinstance(c, str) else c*S
def master(v, style, u=.5):
    setm(v, u); f = Font(); i = f.info
    i.familyName, i.styleName, i.unitsPerEm, i.ascender, i.descender, i.capHeight, i.xHeight = FAM, style, 1000, 800, -200, C, X
    i.versionMajor, i.versionMinor = 1, 0; i.openTypeOS2Type = []
    i.openTypeHheaAscender = i.openTypeOS2TypoAscender = 960; i.openTypeHheaDescender = i.openTypeOS2TypoDescender = -240; i.openTypeHheaLineGap = i.openTypeOS2TypoLineGap = 0
    i.openTypeOS2WinAscent, i.openTypeOS2WinDescent = 1000, 260; i.openTypeOS2Selection = [7]; i.openTypeOS2VendorID = "NONE"
    i.copyright = "Copyright 2027 The Quoin Sans Project Authors (https://github.com/MaasAhsan/quoin-sans)"
    i.openTypeNameLicense = "This Font Software is licensed under the SIL Open Font License, Version 1.1. This license is available with a FAQ at: https://openfontlicense.org"
    i.openTypeNameLicenseURL = "https://openfontlicense.org"
    i.postscriptUnderlinePosition, i.postscriptUnderlineThickness = -100, 50
    def put(name, z, w, uni=None):
        gl = f.newGlyph(name); gl.width = round(w)
        if uni: gl.unicode = uni
        p = gl.getPen()
        for c in z.c:
            r = lambda a: (round(a[0]), round(a[1])); p.moveTo(r(c[0][0]))
            segs = c[:-1] if len(c[-1]) == 2 else c      # closing line is implicit
            for s in segs: p.lineTo(r(s[1])) if len(s) == 2 else p.curveTo(*map(r, s[1:]))
            p.closePath()
        return gl
    nd = put('.notdef', G().rect(60, 0, 500, C).add(pth((110, 50), (450, 50), (450, 650), (110, 650), (110, 50)), True), 560)
    sp = L(235, 215); put('space', G(), sp, 32); put('uni00A0', G(), sp, 160)
    info = {}
    for n, (fn, sb) in GL.items():
        z, w = fn(); l = r = 0
        if sb: l, r = sbv(sb[0]), sbv(sb[1])
        z.map(lambda x, y: (x+l, y)); put(n, z, w+l+r, EXTRA.get(n) or AG.get(n)); info[n] = (l, w)
    for n in set(MARKS.values()):
        put(n+'.mark', mk(n), 0)
        if n in SPC:
            z = mk(n); w = L(330, 430); z.map(lambda x, y: (x+w/2, y+(0 if n in ('cedilla', 'ogonek') else X+L(75, 52)))); put('uni%04X' % SPC[n], z, w, SPC[n])
    comp = {}
    def compose(name, b, m, uni):
        l, w = info[b]; up = b[0].isupper(); gl = f.newGlyph(name); gl.width = f[b].width
        if uni: gl.unicode = uni
        x = l+w/2; y = (C+L(55, 32)) if up else (X+L(75, 52))
        if b in 'hl' or b == 'k': y = A+L(45, 25); 
        if b in ('h', 'l'): x = l+V/2
        if b == 'dotlessj': x = l+w-V/2
        if b in ('L',) and m in ('acute', 'caron'): x = l+CV/2+L(20, 30)
        if b in 'dtlL' and m == 'caron' : m, x, y = 'apos', l+w-L(5, 15)-(w*.35 if b == 'L' else 0), 0
        if m in ('cedilla', 'ogonek', 'commaaccent'):
            y = 0
            if m == 'ogonek': x = l+w-{'a':V,'e':w*.35,'A':CV*.9,'E':w*.25,'u':V,'U':w*.45,'I':CV,'dotlessi':V,'i':V,'a.ss01':V}.get(b, 0)
            if b == 'g': m, y, x = 'commaaccent', None, x
        gl.components.append(Component(b))
        if m == 'apos': gl.components.append(Component('quoteright', (1, 0, 0, 1, round(x), round(A-C)))); gl.width = round(x+DS()+L(40, 30)); return
        if y is None: gl.components.append(Component(m+'.mark', (-1, 0, 0, -1, round(x), round(X+L(-6, 12))))); return
        gl.components.append(Component(m+'.mark', (1, 0, 0, 1, round(x), round(y))))
        comp.setdefault(b, []).append(name)
    for u in list(range(0xC0, 0x180))+[0x218,0x219,0x21A,0x21B,0x1E80,0x1E81,0x1E82,0x1E83,0x1E84,0x1E85,0x1EF2,0x1EF3]:
        d = unicodedata.decomposition(chr(u)).split()
        if len(d) != 2 or d[0][0] == '<': continue
        b, m = chr(int(d[0], 16)), MARKS.get(int(d[1], 16))
        if not m or b not in GL: continue
        if m == 'cedilla' and b in 'GKLNRgklnr': m = 'commaaccent'
        bb = {'i':'dotlessi','j':'dotlessj'}.get(b, b) if m not in ('ogonek',) else b
        compose('uni%04X' % u, bb, m, u)
        if b == 'a': compose('uni%04X.ss01' % u, 'a.ss01', m, None)
    for side, gr in ((1, KERN1), (2, KERN2)):
        for k, v_ in gr.items():
            mem = [x for b in v_.split() for x in [b]+comp.get(b, [])+comp.get({'i':'dotlessi'}.get(b, ''), []) if x in f and '.mark' not in x]
            f.groups['public.kern%d.%s' % (side, k)] = list(dict.fromkeys(mem))
    f.groups['public.kern2.n'] = [x for x in f.groups['public.kern2.n'] if not (x.startswith('uni') and unicodedata.normalize('NFD', chr(int(x[3:7], 16)))[0] == 'i')]
    for p in PAIRS.split('|'):
        a, b, k = p.split()
        if a in KERN1 and b in KERN2: f.kerning[('public.kern1.'+a, 'public.kern2.'+b)] = int(k)
    alts = ['a']+[n[:-5] for n in f.keys() if n.startswith('uni') and n.endswith('.ss01')]
    f.features.text = "languagesystem DFLT dflt;languagesystem latn dflt;\nfeature ss01 { featureNames { name \"Single-storey a\"; };\n"+"\n".join("sub %s by %s.ss01;" % (a, a) for a in sorted(alts))+"\n} ss01;\nfeature calt { sub hyphen greater by arrowright; sub less hyphen by arrowleft; } calt;\nfeature ss02 { featureNames { name \"Trend arrows\"; };\nignore sub [zero one two three four five six seven eight nine percent parenright] [plus hyphen minus]' [zero one two three four five six seven eight nine];\nsub plus' [zero one two three four five six seven eight nine] by plus.trend;\nsub [hyphen minus]' [zero one two three four five six seven eight nine] by minus.trend;\n} ss02;\n"
    f.glyphOrder = ['.notdef', 'space']+[n for n in f.keys() if n not in ('.notdef', 'space')]
    fn = FAM.replace(' ', '')+'-'+style+'.ufo'; f.save('src/'+fn, overwrite=True); return f, fn
if __name__ == '__main__':
    os.chdir(os.path.dirname(os.path.abspath(__file__))); os.makedirs('src', exist_ok=True)
    ds = DesignSpaceDocument(); ax = AxisDescriptor(); ax.name, ax.tag, ax.minimum, ax.default, ax.maximum = 'Weight', 'wght', 300, 400, 800; ds.addAxis(ax)
    ax = AxisDescriptor(); ax.name, ax.tag, ax.minimum, ax.default, ax.maximum = 'Turn', 'TURN', 0, 50, 100; ds.addAxis(ax)
    for v, s, l in ((0, 'Light', 300), (.2, 'Regular', 400), (1, 'ExtraBold', 800)):
        for u in (50, 0, 100):
            sn = s if u == 50 else s+'Turn%d' % u
            f, fn = master(v, sn, u/100); sd = SourceDescriptor(); sd.filename = fn; sd.path = 'src/'+fn; sd.familyName, sd.styleName, sd.location = FAM, sn, {'Weight': l, 'Turn': u}; sd.name = sn; ds.addSource(sd)
    for fam, u in ((FAM, 50), (FAM.replace('Sans', 'Display'), 100)):
        for s, l in (('Light', 300), ('Regular', 400), ('Medium', 500), ('SemiBold', 600), ('Bold', 700), ('ExtraBold', 800)):
            n = InstanceDescriptor(); n.familyName, n.styleName, n.location = fam, s, {'Weight': l, 'Turn': u}; ps = fam.replace(' ', '')+'-'+s
            n.filename = 'inst/%s.ufo' % ps; n.name = ps; n.postScriptFontName = ps
            n.styleMapFamilyName = fam if s in ('Regular', 'Bold') else fam+' '+s; n.styleMapStyleName = 'bold' if s == 'Bold' else 'regular'; ds.addInstance(n)
    ds.write('src/font.designspace'); print('sources written')
