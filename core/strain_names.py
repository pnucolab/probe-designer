"""Match the strain names a user lists to catalogue genomes, with suggestions.

Used by the sample check (core/sample_check.py) and by the API, so the form
and the check apply the same rules.

An entry matches when it is
  * a genome id (exact, or without a version suffix: MGYG000000761 for
    MGYG000000761.1), or
  * a species name, case-insensitive, with GTDB suffixes optional (the '_D'
    in 'Escherichia coli_D', the '_AP' in 'Clostridium_AP scindens').
A name shared by several genomes is ambiguous: the user picks one.

An entry that matches nothing gets suggestions, ranked:
  1. same species epithet, other genus: renamed species
     ('Lactobacillus reuteri' -> 'Limosilactobacillus reuteri_E');
  2. similar spelling of the epithet: typos, or an ending that changed with
     the genus ('Eubacterium rectale' -> 'Agathobacter rectalis'). Spelling
     is judged on the epithet, since a shared genus makes whole names look
     alike;
  3. same genus, only when nothing above is found, labelled as such.
Suggestions are never applied automatically; the user confirms one.
"""

import difflib
import re

_GTDB_SUFFIX = re.compile(r'_[A-Z]+\b')
MAX_OPTIONS = 8


def loose(name):
    """Lower case, GTDB suffixes removed, single spaces."""
    return ' '.join(_GTDB_SUFFIX.sub('', name or '').lower().split())


def _genus_epithet(name):
    words = loose(name).split()
    if not words:
        return '', ''
    return words[0], (words[-1] if len(words) > 1 else '')


def _ratio(a, b):
    return difflib.SequenceMatcher(None, a, b).ratio() if a and b else 0.0


class StrainMatcher:
    """`genomes`: iterable of {'id', 'species', 'catalogue'} (first copy of an
    id wins, as in CatalogueIndex)."""

    def __init__(self, genomes):
        self.genomes = {}
        for g in genomes:
            self.genomes.setdefault(g['id'], g)
        self.by_base, self.by_name, self.by_loose = {}, {}, {}
        self.by_epithet, self.by_genus = {}, {}
        for gid, g in self.genomes.items():
            head, sep, tail = gid.rpartition('.')
            if sep and tail.isdigit():
                self.by_base.setdefault(head, []).append(gid)
            name = g.get('species') or ''
            if not name:
                continue
            self.by_name.setdefault(' '.join(name.lower().split()), []).append(gid)
            self.by_loose.setdefault(loose(name), []).append(gid)
            genus, epithet = _genus_epithet(name)
            if epithet:
                self.by_epithet.setdefault(epithet, []).append(gid)
            if genus:
                self.by_genus.setdefault(genus, []).append(gid)
        self.epithets = list(self.by_epithet)

    def _option(self, gid, why):
        g = self.genomes[gid]
        return {'genome': gid, 'species': g.get('species', ''),
                'catalogue': g.get('catalogue', ''), 'why': why}

    def suggest(self, text):
        """Ranked suggestions for a name that matched nothing."""
        q_genus, q_epi = _genus_epithet(text)
        scored = {}

        def add(gid, score, why):
            if gid not in scored or scored[gid][0] < score:
                scored[gid] = (score, why)

        # Spelling is judged on the species epithet: whole-name similarity is
        # dominated by a shared genus ('Bacteroides vulgatus' would suggest
        # 'Bacteroides ovatus'). A genus spelled almost the same is a typo; a
        # different genus with the same epithet is likely a renamed species.
        if q_epi and len(q_epi) >= 3:
            exact_epithet = q_epi in self.by_epithet
            for epi in difflib.get_close_matches(q_epi, self.epithets, n=10, cutoff=0.8):
                r_epi = 1.0 if epi == q_epi else _ratio(q_epi, epi)
                for gid in self.by_epithet[epi]:
                    genus = _genus_epithet(self.genomes[gid]['species'])[0]
                    r_genus = _ratio(q_genus, genus)
                    # 'Bacteriodes' ~ 'Bacteroides' is a typo; 'Lactobacillus'
                    # inside 'Limosilactobacillus' is a different genus.
                    if r_genus >= 0.8 and abs(len(genus) - len(q_genus)) <= 2:
                        add(gid, 0.8 + 0.1 * r_epi + 0.05 * r_genus, 'similar spelling')
                    elif epi == q_epi:
                        add(gid, 0.85 + 0.05 * r_genus,
                            'same species name, different genus (renamed?)')
                    elif not exact_epithet:
                        # Only when no genome has this exact epithet: an
                        # ending that changed with the genus (rectale/rectalis).
                        add(gid, 0.6 + 0.1 * r_epi,
                            'similar species name, different genus (renamed?)')
        n_genus = 0
        if q_genus and not scored:
            genus_ids = self.by_genus.get(q_genus, [])
            n_genus = len(genus_ids)
            why = ('same genus only (no genome with this species name)' if q_epi
                   else 'in this genus')
            for gid in genus_ids:
                add(gid, 0.3, why)
        ranked = sorted(scored.items(),
                        key=lambda kv: (-kv[1][0], self.genomes[kv[0]].get('species', ''), kv[0]))
        options = [self._option(gid, why) for gid, (_s, why) in ranked[:MAX_OPTIONS]]
        return options, max(len(ranked), n_genus)

    def match(self, text):
        """{'input', 'status': 'matched' | 'ambiguous' | 'unmatched', ...}."""
        tok = text.strip()
        out = {'input': tok}
        if tok in self.genomes:
            ids, how = [tok], 'genome id'
        elif tok in self.by_base:
            ids, how = self.by_base[tok], 'genome id without version'
        elif ' '.join(tok.lower().split()) in self.by_name:
            ids, how = self.by_name[' '.join(tok.lower().split())], 'species name'
        elif loose(tok) in self.by_loose:
            ids, how = self.by_loose[loose(tok)], 'species name without GTDB suffix'
        else:
            ids, how = [], None
        if len(ids) == 1:
            g = self.genomes[ids[0]]
            out.update(status='matched', genome=ids[0], species=g.get('species', ''),
                       catalogue=g.get('catalogue', ''), matched_by=how)
        elif ids:
            ids = sorted(ids)
            out.update(status='ambiguous', matched_by=how, n_options=len(ids),
                       options=[self._option(gid, f'shares the {how}') for gid in ids[:20]])
        else:
            options, n = self.suggest(tok)
            out.update(status='unmatched', options=options, n_options=n)
        return out

    def match_all(self, tokens):
        seen, out = set(), []
        for t in tokens:
            t = (t or '').strip()
            if t and t not in seen:
                seen.add(t)
                out.append(self.match(t))
        return out
