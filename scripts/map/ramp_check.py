#!/usr/bin/env python3
"""The colours a measure takes on the map of repeats, checked for colour blindness by computation.

  python3 scripts/map/ramp_check.py

Reads map.css beside this file, which is the stylesheet the page draws with, so that it cannot check other
colours than the page has: the five stops of the ramp (--ramp-1 to --ramp-5), the surface, the three colours
for what is highlighted and the grey of everything else, once for the light screen and once for the dark one.

The five stops stand at equal steps of a scale, with straight lines in sRGB between them. For a unit's length
a step is tenfold: the first four stops are the colours of 1, 10, 100 and 1,000 bases, the fifth would be
10,000, and the longest unit there is, 2,000 bases, stands a third of a step past the fourth. The other
measures run over all five.

Each stop is put through the simulation of protanopia, deuteranopia and tritanopia of Machado, Oliveira and
Fernandes (2009) at full severity, in linear RGB, and turned into OKLab. Printed for each screen:

  the distance between neighbouring stops, times 100, for ordinary sight and for each simulation
      (8 is the aim and 6 the floor), and the same for the end of the scale of unit length;
  along what the stops stay in order for each: lightness, the blue-yellow axis, the red-green axis;
  how each stop stands on its surface (the contrast of WCAG);
  how near a stop laid thin on the surface comes to another stop, which is what a faint mark could be taken for;
  how far the three colours for what is highlighted stand from the ends of the ramp.

It ends with an error if two neighbouring stops are under the floor for any kind of sight. Plain Python.
"""
import math
import os
import re
import sys

MACHADO = {'protan': [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
           'deutan': [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]],
           'tritan': [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]]}
SIGHTS = (None, 'protan', 'deutan', 'tritan')
AIM, FLOOR = 8.0, 6.0
STEP = 10                # a unit's length: one stop for every tenfold step, from 1 base
LONGEST = 2000           # the longest unit tandem.py looks for, where the scale of unit length ends
CSS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'map.css')


def rgb(h):
    return [int(h[k:k + 2], 16) / 255 for k in (1, 3, 5)]


def linear(c):
    return [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in c]


def oklab(c):
    r, g, b = c
    l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b) ** (1 / 3)
    m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b) ** (1 / 3)
    s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b) ** (1 / 3)
    return [0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s, 1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
            0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s]


def seen(h, sight=None):
    """A colour written as #rrggbb, as OKLab for one kind of sight."""
    c = linear(rgb(h))
    if sight:
        c = [max(0.0, min(1.0, sum(MACHADO[sight][k][j] * c[j] for j in range(3)))) for k in range(3)]
    return oklab(c)


def apart(h1, h2, sight=None):
    return 100 * math.dist(seen(h1, sight), seen(h2, sight))


def contrast(h1, h2):
    lum = sorted((0.2126 * r + 0.7152 * g + 0.0722 * b for r, g, b in (linear(rgb(h1)), linear(rgb(h2)))), reverse=True)
    return (lum[0] + 0.05) / (lum[1] + 0.05)


def between(h1, h2, share):
    """The colour a share of the way from one to the other, as the page draws it: a straight line in the bytes of sRGB."""
    return '#' + ''.join(f'{round(255 * (a + (b - a) * share)):02x}' for a, b in zip(rgb(h1), rgb(h2)))


def screens(path=CSS):
    """The colour variables of the light screen and of the dark one: the first block that sets --ramp-1, and the next."""
    found = [dict(re.findall(r'--([\w-]+):\s*(#[0-9a-fA-F]{6})', body)) for body in re.findall(r'\{([^{}]*--ramp-1[^{}]*)\}', open(path).read())]
    if len(found) < 2 or any(f'ramp-{k}' not in v for v in found[:2] for k in range(1, 6)):
        sys.exit(f'{path} does not give five stops of the ramp for a light and for a dark screen')
    return {'light': found[0], 'dark': found[1]}


def measure(path=CSS):
    """For each screen: the stops, the distances between neighbours for each kind of sight, and the least of them."""
    out = {}
    for screen, v in screens(path).items():
        stops = [v[f'ramp-{k}'] for k in range(1, 6)]
        share = math.log(LONGEST / STEP ** 3, STEP)                       # how far past the fourth stop the longest unit stands, in steps
        gaps = {sight: [apart(stops[k], stops[k + 1], sight) for k in range(4)] for sight in SIGHTS}
        out[screen] = {'vars': v, 'stops': stops, 'gaps': gaps, 'least': min(min(g) for g in gaps.values()),
                       'end': between(stops[3], stops[4], share), 'share': share}
    return out


def least_apart(path=CSS):
    """The least distance between neighbouring stops over both screens and every kind of sight."""
    return min(m['least'] for m in measure(path).values())


def main():
    failed = False
    print(f'The colours of a measure, as {os.path.basename(CSS)} gives them. Distances are in OKLab, times 100; {AIM:g} is the aim and {FLOOR:g} the floor.')
    for screen, m in measure().items():
        v, stops, end = m['vars'], m['stops'], m['end']
        surface = v['surface']
        print(f'\n{screen} screen, surface {surface}')
        stands = ['1 base', '10 bases', '100 bases', '1,000 bases', '10,000 bases: no unit is that long, the other measures reach it']
        for k, h in enumerate(stops):
            L, a, b = seen(h)
            print(f'  stop {k + 1}  {h}  lightness {L:.3f}  chroma {math.hypot(a, b):.3f}  hue {math.degrees(math.atan2(b, a)) % 360:5.1f}  on the surface {contrast(h, surface):5.2f} to 1  {stands[k]}')
        print(f'  the scale of unit length ends at {LONGEST:,} bases, {m["share"]:.2f} of a step past stop 4: {end}, on the surface {contrast(end, surface):.2f} to 1')
        print('  between neighbouring stops:   1 to 2   2 to 3   3 to 4   4 to 5   | stop 4 to the end at 2,000 bases, a third of a step | in order along')
        way = 1 if screen == 'dark' else -1                               # lightness goes down along the ramp on the light screen and up on the dark one
        for sight in SIGHTS:
            labs = [seen(h, sight) for h in stops]
            order = [name for name, ok in (('lightness', all(way * (labs[k + 1][0] - labs[k][0]) > 0.005 for k in range(4))),
                                           ('blue-yellow', all(labs[k + 1][2] - labs[k][2] > 0.003 for k in range(4))),
                                           ('red-green', all(labs[k + 1][1] - labs[k][1] > 0.003 for k in range(4)))) if ok]
            gaps = m['gaps'][sight]
            print(f'    {sight or "ordinary":9s}                  {gaps[0]:5.1f}    {gaps[1]:5.1f}    {gaps[2]:5.1f}    {gaps[3]:5.1f}   |   {apart(stops[3], end, sight):5.1f}'
                  f'                                             | {", ".join(order) or "none"}' + (f'   under the aim of {AIM:g}' if min(gaps) < AIM else ''))
            failed = failed or min(gaps) < FLOOR
        print(f'  the least between neighbouring stops: {m["least"]:.2f}')
        print('  a stop laid thin on the surface (at a tenth to nineteen twentieths), and the nearest it comes to another stop:')
        for sight in SIGHTS:
            near = min((apart(between(surface, h, share / 20), other, sight), j + 1, i + 1, share / 20)
                       for j, h in enumerate(stops) for i, other in enumerate(stops) if i != j for share in range(2, 20))
            far = min(apart(between(surface, h, share / 20), other, sight)
                      for j, h in enumerate(stops) for i, other in enumerate(stops) if abs(i - j) >= 2 for share in range(2, 20))
            print(f'    {sight or "ordinary":9s} {near[0]:5.1f}  (stop {near[1]} at {near[3]:.2f}, beside stop {near[2]});  beside a stop two or more steps away: {far:5.1f}')
        print('  the colours for what is highlighted, from stop 1, from the end at 2,000 bases and from stop 5 (ordinary, protan, deutan, tritan):')
        for k in (1, 2, 3):
            g = v[f's{k}']
            print(f'    group {k} {g}   ' + '   |   '.join(' '.join(f'{apart(g, h, s):5.1f}' for s in SIGHTS) for h in (stops[0], end, stops[4])))
        print(f'  the grey of everything else while something is highlighted, {v["mute"]}, from each stop for ordinary sight: ' + ' '.join(f'{apart(v["mute"], h):.1f}' for h in stops))
    if failed:
        sys.exit(f'two neighbouring stops are under {FLOOR:g} apart')


if __name__ == '__main__':
    main()
