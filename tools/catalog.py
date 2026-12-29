"""Build the two reader indexes using the study titles and relative paths."""
from html import escape
from pathlib import Path

root = Path(__file__).resolve().parents[1]
folder = root / 'research'
groups = [
    ('Time and dimensions', 1, 11, 'How can a stationary state describe change? What could keep some dimensions small?'),
    ('Initial conditions', 12, 17, 'Compare ways to start expansion and examine how the assumed initial state affects the answer.'),
    ('Records and the arrow of time', 18, 29, 'Follow a correlation into a memory. Test whether the memory distinguishes past from future.'),
    ('Bounces and particle production', 30, 36, 'Follow the particle counts through a hypothetical bounce, reheating and decay.'),
    ('Survival of a matter preference', 37, 44, 'Check whether a region selects the same sign everywhere and whether heating can erase it.'),
    ('Sign and abundance', 45, 49, 'Separate the direction of an asymmetry from its size and compare a proposed source with neutrino constraints.'),
]
md = ['# Research index', '[Project overview](../README.md) · [Edited Q&A](../CONVERSATION.md) · [Reproduction guide](../REPRODUCE.md)',
      'Each study includes its assumptions and local instructions. The numbered series explores several models. Parameters and sign conventions can change between studies. Steps 01–05 use editorial numbering for the early notes.',
      'Download the project and open [labs.html](../labs.html) locally to use the interactive experiments. On GitHub the HTML links display source code.']
labs = []
def add_group(name, intro, studies):
    md.extend(['## '+name, intro])
    rows = ['| Study | Interactive file |','| --- | --- |']
    for p in studies:
        lines = (p/'README.md').read_text(encoding='utf8').splitlines()
        title = lines[0].split(' · ')[-1].strip()
        if p.name == '48-bounce':
            title = lines[1].strip('# ')
        number = p.name[:2] if p.name[:2].isdigit() else ''
        heading = (number+' · ' if number else '') + title
        lab = next(p.glob('*.html'),None)
        link = '—'
        if lab:
            link = '[HTML]('+lab.relative_to(folder).as_posix()+')'
            labs.append((name, heading, lab.relative_to(root).as_posix()))
        rows.append(f'| [{heading}]({p.relative_to(folder).as_posix()}/) | {link} |')
    md.append('\n'.join(rows))

add_group('Overview','Start with the six questions that motivated the project.',[folder/'six-questions'])
for name,first,last,summary in groups:
    add_group(name,summary,[next(folder.glob(f'{i:02d}-*')) for i in range(first,last+1)])
add_group('Dark sector interactions','A parallel series considers what a laboratory detector could measure.',
          [folder/'portals'/s for s in ('thermal','abundances','portal','higgs','radiative','symmetry')])
(folder/'README.md').write_text('\n\n'.join(md)+'\n',encoding='utf8')
template = (root/'tools/labs.template').read_text(encoding='utf8')
items = '\n'.join(f'<li><a href="{escape(link)}"><small>{escape(name)}</small>{escape(title)}<span aria-hidden="true">↗</span></a></li>' for name,title,link in labs)
(root/'labs.html').write_text(template.replace('LAB_LIST',items).replace('LAB_COUNT',str(len(labs))),encoding='utf8')
