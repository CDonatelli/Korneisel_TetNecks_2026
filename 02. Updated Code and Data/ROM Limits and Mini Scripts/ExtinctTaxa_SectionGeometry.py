"""
Builds ExtinctTaxa_SectionGeometry.csv: cross-section and bone-continuity measurements of the
neck vertebrae of the extinct taxa (Extended Data Fig. 2) and the sturgeon (ED Fig. 1D and Fig. 1a),
used by the neck model in SturgeonDataPlottingCode (section 3).

HOW TO RUN
1) Extract the figure images from the paper PDF (needs poppler: `brew install poppler` on a Mac):
     pdfimages -f 2  -l 2  -png s41586-026-11158-3.pdf fig1     # Fig. 1 panels; fig1-004.png = sturgeon (Fig. 1a)
     pdfimages -f 9  -l 9  -j   s41586-026-11158-3.pdf ed1      # ed1-000.jpg  = Extended Data Fig. 1
     pdfimages -f 10 -l 10 -png s41586-026-11158-3.pdf ed2img   # ed2img-000.png = Extended Data Fig. 2
2) Run from the same folder:  python3 ExtinctTaxa_SectionGeometry.py
   Needs numpy, scipy and pillow (pip install numpy scipy pillow).
3) Output: ExtinctTaxa_SectionGeometry.csv

The pixel boxes, thresholds and region numbers below are specific to the published figure images.

WHAT IT MEASURES
- Anterior view of each vertebra = a cross-sectional slice. Each enclosed region of the drawing is
  classed as bone, notochord, or other canal (neural canal, foramina). From the slice:
    A_bone_cm2, A_bone_above_noto_cm2, A_noto_cm2, D_noto_cm (diameter of a circle with that area),
    I_bone_lat_cm4 = sum of (x - x_noto)^2 dA over bone (lateral flexion, about the notochord),
    I_bone_dv_cm4  = sum of (y - y_noto)^2 dA over bone (extension, about the notochord),
    top_above_noto_cm, noto_above_bottom_cm = column extent above and below the notochord centre.
- Lateral view of the neck = how continuous the bone is along the neck. Each vertebra is filled in, and
  for every row of pixels, continuity c(y) = fraction of the series length that is bone.
  cont_top ... cont_bottom = mean continuity in each fifth of the height.
- Combined ("CT" layer model): the two views are matched by height (top of bone = 0, bottom = 1), and
  each bone pixel is weighted by 1/j(y), where j = 1 - c is the joint (soft tissue) fraction at that
  height, floored at 0.02 where bones overlap in the drawing:
    S_lat_cm4 = sum (x - x_noto)^2 dA / j(y),   S_dv_cm4 = sum (y - y_noto)^2 dA / j(y)
    mean_joint_frac = average j over the bone pixels
- Sturgeon: the idealized slice in ED Fig. 1D, scaled to the mean tested Position 1 column
  (0.9218 cm wide x 1.9438 cm tall), with continuity from the arches drawn in Fig. 1a, measured
  the same way as the fossils.
"""
import numpy as np, csv
from PIL import Image
from scipy import ndimage as ndi

JMIN = 0.02                                              # minimum joint fraction (bones overlapping)

def fill_drawing(mask, r):
    """Fill the inside of outlined shapes: thicken lines, fill holes, thin back down."""
    return ndi.binary_erosion(ndi.binary_fill_holes(ndi.binary_dilation(mask, iterations=r)), iterations=r) | mask

def continuity_profile(filled):
    """Fraction of each row (top to bottom) that is bone, across the length of the series."""
    ys, xs = np.where(filled)
    return np.array([filled[y, xs.min():xs.max()+1].mean() for y in range(ys.min(), ys.max()+1)])

def section_values(bone, noto, xc, yc, sx, sy, prof):
    """Areas, second moments and S values for one slice. sx, sy = cm per pixel."""
    ys, xs = np.where(bone)
    top, bot = ys.min(), ys.max()
    c = np.interp((ys - top)/(bot - top), np.linspace(0, 1, len(prof)), prof)
    j = np.clip(1 - c, JMIN, 1)
    dA = sx*sy
    dx2 = ((xs - xc)*sx)**2
    dy2 = ((ys - yc)*sy)**2
    return dict(A_bone_cm2=bone.sum()*dA, A_bone_above_noto_cm2=(ys < yc).sum()*dA,
                I_bone_lat_cm4=dx2.sum()*dA, I_bone_dv_cm4=dy2.sum()*dA,
                S_lat_cm4=(dx2/j).sum()*dA, S_dv_cm4=(dy2/j).sum()*dA,
                top_above_noto_cm=(yc - top)*sy, noto_above_bottom_cm=(bot - yc)*sy,
                mean_joint_frac=j.mean(),
                cont=[float(np.mean(v)) for v in np.array_split(prof, 5)])

# ======================= EXTINCT TAXA (Extended Data Fig. 2) =======================
ed2 = np.array(Image.open('ed2img-000.png').convert('L'))
names = {'Eusthenopteron':'Eusthenopteron foordi', 'Tiktaalik':'Tiktaalik roseae',
         'Acanthostega':'Acanthostega gunnari', 'Greererpeton':'Greererpeton burkemorani',
         'Whatcheeria':'Whatcheeria deltae', 'Trimerorhachis':'Trimerorhachis insignis'}

# Anterior views: pixel box (x0, y0, x1, y1) and scale (pixels per 1 cm scale bar)
ant_box = {'Eusthenopteron':(140,540,460,1060), 'Tiktaalik':(900,480,1260,1000), 'Acanthostega':(1600,480,1900,1010),
           'Greererpeton':(780,1580,1260,2043), 'Whatcheeria':(150,1440,520,2043), 'Trimerorhachis':(1660,1540,2000,2043)}
ant_px_per_cm = {'Eusthenopteron':106, 'Tiktaalik':153, 'Acanthostega':146,
                 'Greererpeton':99, 'Whatcheeria':64, 'Trimerorhachis':138}
# Enclosed regions (numbered by scipy.ndimage.label) that are NOT bone
canal_ids = {'Eusthenopteron':[], 'Tiktaalik':[], 'Acanthostega':[3], 'Greererpeton':[8],
             'Whatcheeria':[3, 5, 14],          # neural canal, opening in the spine, notochordal canal
             'Trimerorhachis':[16, 7]}
# How the notochord is found:
#   a region number; "split N" = region N is shared with the neural canal, so keep only its wide lower
#   part; "gap A B" = no enclosed canal, so fit a circle into the widest gap between crescents A and B
noto_rule = {'Eusthenopteron':'gap 3 4', 'Tiktaalik':'gap 4 5', 'Acanthostega':'split 3',
             'Greererpeton':'split 8', 'Whatcheeria':[14], 'Trimerorhachis':[16]}

# Lateral views: pixel box and scale
lat_box = {'Eusthenopteron':(0,170,720,500), 'Tiktaalik':(1040,100,1400,450), 'Acanthostega':(1500,150,2114,440),
           'Greererpeton':(780,1220,1440,1520), 'Whatcheeria':(0,1230,700,1470), 'Trimerorhachis':(1600,1170,2114,1525)}

rows = []
for k in names:
    # --- anterior view: classify regions ---
    x0, y0, x1, y1 = ant_box[k]
    s = ant_px_per_cm[k]
    lines = ndi.binary_closing(ed2[y0:y1, x0:x1] < 140, iterations=1)
    lab, n = ndi.label(~lines)                                        # number the enclosed regions
    border = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    drawing = ~np.isin(lab, border) | lines                           # everything inside the outline
    big, nb = ndi.label(drawing)
    sizes = ndi.sum(drawing, big, range(1, nb + 1))
    drawing = np.isin(big, np.where(sizes > 2000)[0] + 1)             # drop scale bar and labels
    bone = drawing & ~np.isin(lab, canal_ids[k])

    rule = noto_rule[k]
    if isinstance(rule, list):
        noto = np.isin(lab, rule)
    elif rule.startswith('split'):
        region = lab == int(rule.split()[1])
        widths = region.sum(1)
        noto = region.copy()
        noto[:np.where(widths > 0.6*widths.max())[0].min()] = False
    else:                                                             # 'gap A B'
        a, b = [int(v) for v in rule.split()[1:]]
        best = (0, 0, 0, 0)
        for y in np.where(np.isin(lab, [a, b]).any(1))[0]:
            xa, xb = np.where(lab[y] == a)[0], np.where(lab[y] == b)[0]
            if len(xa) and len(xb) and xb.min() - xa.max() > best[0]:
                best = (xb.min() - xa.max(), y, xa.max(), xb.min())
        gap, ygap, xa, xb = best
        yy, xx = np.mgrid[:lab.shape[0], :lab.shape[1]]
        noto = (((xx - (xa + xb)/2)**2 + (yy - ygap)**2) <= (gap/2)**2) & ~bone
    ny, nx = np.where(noto)
    yc, xc = ny.mean(), nx.mean()                                     # notochord centre = bending axis

    # --- lateral view: continuity profile ---
    x0, y0, x1, y1 = lat_box[k]
    filled = fill_drawing(ed2[y0:y1, x0:x1] < 200, r=6)
    big, nb = ndi.label(filled)
    sizes = ndi.sum(filled, big, range(1, nb + 1))
    filled = np.isin(big, np.where(sizes > 3000)[0] + 1)
    prof = continuity_profile(filled)

    v = section_values(bone, noto, xc, yc, 1/s, 1/s, prof)
    v.update(Taxon=names[k], A_noto_cm2=noto.sum()/s**2, D_noto_cm=2*np.sqrt(noto.sum()/np.pi)/s)
    rows.append(v)

# ======================= STURGEON (ED Fig. 1D slice, Fig. 1a continuity) =======================
ed1 = np.array(Image.open('ed1-000.jpg').convert('RGB')).astype(int)
crop = ed1[2050:3200, 180:900]
R, G, B = crop[..., 0], crop[..., 1], crop[..., 2]
black = (R < 120) & (G < 120) & (B < 120) & ~(B > R + 40)            # black outlines (not the blue lines)
black[:130] = False                                                   # drop the fish silhouette icon
yy, xx = np.mgrid[:crop.shape[0], :crop.shape[1]]
xc, yc, D = 361, 843, 409                                             # notochord circle (pixels)
noto = ((xx - xc)**2 + (yy - yc)**2) <= (D/2)**2
cart = ndi.binary_fill_holes(ndi.binary_closing(black, iterations=4)) & ~noto      # arches
lab, n = ndi.label(cart)
cart = np.isin(lab, np.where(ndi.sum(cart, lab, range(1, n + 1)) > 500)[0] + 1)
low = np.zeros_like(black); low[980:] = black[980:]
cart |= ndi.binary_fill_holes(ndi.binary_closing(low, iterations=12)) & ~noto      # basiventrals
ys, xs = np.where(cart | noto)
sx = 0.9218/(xs.max() - xs.min())                                     # scale to the tested columns
sy = 1.9438/(ys.max() - ys.min())

fig1a = np.array(Image.open('fig1-004.png').convert('RGB')).astype(int)
R, G, B = fig1a[..., 0], fig1a[..., 1], fig1a[..., 2]
beige = (R > 200) & (G > 160) & (B > 110) & (R - B > 30)              # arch outlines in Fig. 1a
prof = continuity_profile(fill_drawing(beige[130:270, 960:1306], r=2))

v = section_values(cart, noto, xc, yc, sx, sy, prof)
rows.append(dict(Taxon='Acipenser fulvescens (sturgeon)', A_bone_cm2=v['A_bone_cm2'],
                 I_bone_lat_cm4=v['I_bone_lat_cm4'], I_bone_dv_cm4=v['I_bone_dv_cm4'],
                 S_lat_cm4=v['S_lat_cm4'], S_dv_cm4=v['S_dv_cm4'], mean_joint_frac=v['mean_joint_frac']))

# ======================= WRITE CSV =======================
cols = ['Taxon','A_bone_cm2','A_bone_above_noto_cm2','A_noto_cm2','D_noto_cm','I_bone_lat_cm4','I_bone_dv_cm4',
        'S_lat_cm4','S_dv_cm4','top_above_noto_cm','noto_above_bottom_cm','mean_joint_frac',
        'cont_top','cont_2','cont_mid','cont_4','cont_bottom']
digits = dict(A_bone_cm2=3, A_bone_above_noto_cm2=3, A_noto_cm2=3, D_noto_cm=3, I_bone_lat_cm4=4, I_bone_dv_cm4=4,
              S_lat_cm4=4, S_dv_cm4=4, top_above_noto_cm=3, noto_above_bottom_cm=3, mean_joint_frac=3)
with open('ExtinctTaxa_SectionGeometry.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(cols)
    for r in rows:
        if 'cont' in r:
            r.update(zip(['cont_top','cont_2','cont_mid','cont_4','cont_bottom'], [round(c, 2) for c in r['cont']]))
        if r['Taxon'].startswith('Acipenser'):                       # sturgeon: small values, keep 5 places
            digits_use = {k: 5 for k in digits}
        else:
            digits_use = digits
        w.writerow([r['Taxon']] + [round(float(r[c]), digits_use[c]) if c in digits_use and c in r
                                   else r.get(c, '') for c in cols[1:]])
print(open('ExtinctTaxa_SectionGeometry.csv').read())
