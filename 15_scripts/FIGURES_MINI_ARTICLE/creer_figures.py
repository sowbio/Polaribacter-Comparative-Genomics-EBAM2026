from pathlib import Path
from PIL import Image, ImageDraw, ImageFont, ImageOps, ImageChops
import subprocess, shutil, io, csv

R = Path('/root/polaribacter-pangenome')
O = R/'16_rapport_final'/'MES_6_FIGURES'
(O/'PANNEAUX').mkdir(parents=True, exist_ok=True)
Image.MAX_IMAGE_PIXELS = 250000000

sources = [
    p
    for f in [
        R/'13_figures',
        R/'14_wp8_reference_validation',
        R/'16_rapport_final'/'FIGURES_ARTICLE',
        R/'16_rapport_final'/'FIGURES_PNG'
    ]
    if f.exists()
    for p in f.rglob('*')
    if p.is_file()
    and p.suffix.lower() in ('.png', '.jpg', '.svg')
]

def find(n):
    c = [p for p in sources if p.stem.lower() == n.lower()]
    if not c:
        c = [p for p in sources if n.lower() in p.stem.lower()]
    return sorted(
        c,
        key=lambda p: (
            0 if p.suffix == '.png' else 1,
            len(str(p))
        )
    )[0] if c else None

def special(n):
    if n == 'CIRCLE':
        for ext in ('.jpg', '.png'):
            p = R/'16_rapport_final'/'FIGURES_ARTICLE'/(
                'FIGURE_1A_Pangenome_Polaribacter' + ext
            )
            if p.exists():
                return p
        c = [
            p
            for f in Path('/mnt/c/Users').glob('*/Downloads')
            for p in f.glob('*.svg')
            if 'polaribacter' in p.name.lower()
            and 'pangenome' in p.name.lower()
        ]
        return c[-1] if c else None

    if n == 'TREE':
        c = [
            p for p in sources
            if 'wp2_phylogen' in str(p).lower()
            and any(s in p.stem.lower()
                    for s in ('tree', 'arbre', 'phylo'))
            and not any(s in p.stem.lower()
                        for s in ('pcoa', 'heatmap'))
        ]
        return sorted(
            c,
            key=lambda p: (
                0 if p.suffix == '.png' else 1,
                len(str(p))
            )
        )[0] if c else None

    return find(n)

def font(n, b=False):
    f = '/usr/share/fonts/truetype/dejavu/DejaVuSans'
    f += '-Bold.ttf' if b else '.ttf'
    return ImageFont.truetype(f, n)

def count_image():
    im = Image.new('RGB', (1400, 1050), 'white')
    d = ImageDraw.Draw(im)
    d.text(
        (40, 30),
        'Répartition des 41 MAGs',
        font=font(40, True),
        fill='#243847'
    )
    clades = ['1-a', '1-b', '2-a', '2-b', '3-a', '3-b']
    nums = [9, 5, 11, 4, 6, 6]
    cols = [
        '#2878b5', '#65b4dc', '#e78b36',
        '#e4bb64', '#269c88', '#9462ac'
    ]
    for i, (cl, n, col) in enumerate(zip(clades, nums, cols)):
        y = 135 + i * 140
        d.text((80, y+15), cl, font=font(38, True), fill='#333333')
        d.rectangle((240, y, 240+80*n, y+75), fill=col)
        d.text(
            (260+80*n, y+14),
            str(n),
            font=font(36),
            fill='#333333'
        )
    d.text(
        (40, 990),
        '7 isolats supplémentaires dans le jeu global',
        font=font(25),
        fill='#555555'
    )
    return im

def open_image(p):
    if not p:
        return None
    try:
        if p.suffix.lower() == '.svg':
            cmd = shutil.which('rsvg-convert')
            if not cmd:
                return None
            b = subprocess.run(
                [
                    cmd, '--width', '2600',
                    '--background-color', 'white', str(p)
                ],
                stdout=subprocess.PIPE,
                check=True,
                timeout=180
            ).stdout
            im = Image.open(io.BytesIO(b)).convert('RGB')
        else:
            with Image.open(p) as f:
                im = ImageOps.exif_transpose(f).convert('RGB')
        im.thumbnail((2600, 2600))
        return im
    except Exception as e:
        print('Conversion impossible:', p, e)
        return None

def place(canvas, image, xywh):
    x, y, w, h = xywh
    s = image.copy()
    s.thumbnail((600, 600))
    mask = ImageChops.difference(
        s, Image.new('RGB', s.size, 'white')
    ).convert('L')
    box = mask.point(lambda q: 255 if q > 20 else 0).getbbox()
    if box:
        fx = image.width/s.width
        fy = image.height/s.height
        p = int(min(image.size) * .035)
        image = image.crop((
            max(0, int(box[0]*fx)-p),
            max(0, int(box[1]*fy)-p),
            min(image.width, int(box[2]*fx)+p),
            min(image.height, int(box[3]*fy)+p)
        ))
    image.thumbnail((w, h), Image.Resampling.LANCZOS)
    canvas.paste(
        image,
        (x+(w-image.width)//2, y+(h-image.height)//2)
    )

figs = [
    ('01_PANGENOME_PHYLOGENIE', [
        'CIRCLE',
        'TREE',
        'WP7_F01_PCoA_Pangenome_presence',
        'COUNTS'
    ]),
    ('02_CAZYMES', [
        'WP7_F02_PCoA_CAZyme_density',
        'WP7_F10_CAZyme_density_heatmap',
        'WP7_F08_CAZyme_effect_sizes',
        'WP7_F05_CAZyme_clustering'
    ]),
    ('03_PUL_SUBSTRATS', [
        'WP6_F06_substrate_prevalence',
        'WP6_F07_substrate_density',
        'WP6_F08_assignment_status',
        'WP7_F04_PCoA_PUL_substrate_density'
    ]),
    ('04_ARCHITECTURES', [
        'WP6_F10_Laminarin_like_architecture',
        'WP6_F11_Alpha_glucan_like_architecture',
        'WP6_F13_Xylan_like_architecture',
        'WP6_F14_Alginate_like_architecture'
    ]),
    ('05_ROBUSTESSE', [
        'WP7_F06_multivariate_effect_sizes',
        'WP7_F07_multivariate_robustness',
        'WP6_F20_window_size_sensitivity',
        'WP6_F22_dbCANsub_agreement'
    ]),
    ('06_SYNTENIES', [
        'WP8_07_synteny_clade2a',
        'FIG_synteny_3-a',
        'FIG_synteny_3-b',
        'FIG_families_3a_3b'
    ])
]

rows = []
overview = Image.new('RGB', (1450, 2250), 'white')

for i, (name, parts) in enumerate(figs, 1):
    board = Image.new('RGB', (3000, 3150), 'white')
    d = ImageDraw.Draw(board)
    d.text(
        (50, 20),
        f'FIGURE {i} : {name.replace("_", " ")}',
        font=font(45, True),
        fill='#214a60'
    )

    for j, term in enumerate(parts):
        x = 50 + (j % 2)*1480
        y = 130 + (j // 2)*1500

        d.rounded_rectangle(
            (x, y, x+1430, y+1430),
            radius=15,
            outline='#c0cad1',
            width=3
        )

        d.text(
            (x+25, y+18),
            'ABCD'[j],
            font=font(55, True),
            fill='#235e7d'
        )

        p = special(term) if term in ('CIRCLE', 'TREE') else find(term)
        im = count_image() if term == 'COUNTS' else open_image(p)
        status = 'OK' if im else 'MANQUANT'

        if im:
            place(board, im, (x+30, y+115, 1370, 1270))
            indiv = Image.new('RGB', (2000, 1900), 'white')
            place(indiv, im, (30, 30, 1940, 1840))
            indiv.save(
                O/'PANNEAUX'/f'{i:02d}{"ABCD"[j]}_{term}.jpg',
                quality=92,
                dpi=(300, 300)
            )
        else:
            d.text(
                (x+110, y+650),
                'IMAGE MANQUANTE',
                font=font(45, True),
                fill='#b34242'
            )

        print(f'{i}{"ABCD"[j]} {status} : {term}', flush=True)
        rows.append([i, 'ABCD'[j], term, status, str(p) if p else ''])

    board.save(O/f'{name}.jpg', quality=93, dpi=(300, 300))
    board.save(
        O/f'{name}.png',
        compress_level=1,
        dpi=(300, 300)
    )
    board.thumbnail((700, 700))
    overview.paste(
        board,
        (20+(i-1)%2*720, 10+(i-1)//2*750)
    )

    print('FIGURE TERMINÉE :', name, flush=True)

overview.save(O/'APERCU_6_FIGURES.jpg', quality=85)

with (O/'SOURCES.csv').open(
    'w', newline='', encoding='utf-8-sig'
) as f:
    w = csv.writer(f, delimiter=';')
    w.writerow(['Figure', 'Panneau', 'Source', 'Etat', 'Chemin'])
    w.writerows(rows)

print('Création de 6 figures terminée.')
print('PANNEAUX DISPONIBLES :', sum(r[3]=='OK' for r in rows), '/24')
print('DOSSIER :', O)
