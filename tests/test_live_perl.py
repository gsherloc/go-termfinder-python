"""Optional full-dataset parity against a built Perl GO-TermFinder checkout."""

from dataclasses import asdict
from itertools import cycle
import json
import math
import os
from pathlib import Path
from random import Random
from subprocess import check_output
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from go_termfinder import Annotations, Ontology, TermFinder

PERL_ROOT = os.environ.get("GOTF_PERL_ROOT")
ORACLE = Path(__file__).resolve().parents[1] / "tools" / "perl_oracle.pl"


@unittest.skipUnless(PERL_ROOT, "Set GOTF_PERL_ROOT to run the live Perl comparison")
class LivePerlParityTest(unittest.TestCase):
    def test_yeast_cluster_with_identical_draws(self):
        root = Path(PERL_ROOT).resolve()
        obo = root / "t/gene_ontology_edit.obo"
        gaf = root / "t/gene_association.sgd"
        annotations = Annotations.from_gaf(gaf)
        genes = ("YPL250C MET11 MXR1 MET17 SAM3 MET28 STR3 MMP1 MET1 YIL074C MHT1 "
                 "MET14 MET16 MET3 MET10 ECM17 MET2 MUP1 MET6").split()
        query_ids = sorted({annotations.resolve(name) for name in genes})
        pool = sorted(annotations.database_ids)
        rng = Random(902)
        draws = [query_ids] + [rng.sample(pool, len(query_ids)) for _ in range(9)]
        case = {"name": "yeast", "genes": genes, "correction": "simulation",
                "calculate_fdr": True, "draws": draws}
        env = dict(os.environ, PERL5LIB=os.pathsep.join(str(root / path) for path in ("blib/lib", "blib/arch")))
        with TemporaryDirectory() as directory:
            fixture = Path(directory, "cases.json")
            fixture.write_text(json.dumps([case]))
            data = check_output([os.environ.get("GOTF_PERL", "perl"), ORACLE, obo, gaf, fixture], env=env)
        expected = json.loads(data)["yeast"]

        finder = TermFinder(Ontology.from_obo(obo), annotations)
        with patch.object(finder, "_sample_ids", side_effect=cycle(draws)) as sampler:
            results = finder.find_terms(genes, correction="simulation", calculate_fdr=True)
        self.assertEqual(sampler.call_count, expected["draws"])
        self.assertEqual(len(results), len(expected["results"]))
        for result, reference in zip(results, expected["results"]):
            for key, value in asdict(result).items():
                with self.subTest(go_id=result.go_id, field=key):
                    if isinstance(value, float):
                        self.assertTrue(math.isclose(value, reference[key], rel_tol=5e-10, abs_tol=1e-14),
                                        (value, reference[key]))
                    else:
                        self.assertEqual(value, reference[key])
