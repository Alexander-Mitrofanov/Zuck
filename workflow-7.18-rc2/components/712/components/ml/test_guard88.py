"""Regression cases for per-owner demotion budgets and repeat restoration."""

import unittest

from guard88 import protect


R = "AACGTA"
T = "AACCGA"


def call(target, sequence, strict, primary=0):
    return dict(target=target, sequence=sequence, strict=strict, primary=primary)


def family(n):
    # Double each binary digit to separate types by at least two substitutions.
    words = [
        "AA" + "".join("AA" if c == "0" else "CC" for c in f"{i:05b}") + "AA"
        for i in range(n)
    ]
    calls = [call("repeat", R, 0.01)]
    calls.extend(call("spacer", s, i / 100) for i, s in enumerate(words))
    return words, calls, [(R, s, None) for s in words]


class GuardTests(unittest.TestCase):
    def test_empty_and_unlinked(self):
        self.assertEqual(protect([], []), dict(repeat=set(), spacer=set()))
        calls = [call("repeat", R, 0, 1), call("repeat", T, 1)]
        self.assertEqual(protect(calls, []), dict(repeat={R}, spacer=set()))

    def test_small_family_counts_distinct_types(self):
        words, calls, links = family(9)
        actual = protect(calls, links + links)
        self.assertEqual(actual, dict(repeat={R}, spacer=set(words)))

    def test_integer_budget_and_primary_immunity(self):
        for n in (10, 19, 20):
            with self.subTest(n=n):
                words, calls, links = family(n)
                calls[1]["primary"] = 1
                keep = protect(calls, links)
                self.assertEqual(
                    set(words) - keep["spacer"], set(words[1 : 1 + n // 10])
                )
                self.assertIn(words[0], keep["spacer"])
                self.assertEqual(keep["repeat"], {R})

    def test_tied_block_crosses_boundary(self):
        words, calls, links = family(20)
        calls[3]["strict"] = calls[2]["strict"]
        self.assertEqual(protect(calls, links)["spacer"], set(words[1:]))
        calls[1]["strict"] = calls[2]["strict"]
        self.assertEqual(protect(calls, links)["spacer"], set(words))

    def test_tie_fits_budget(self):
        words, calls, links = family(20)
        calls[2]["strict"] = calls[1]["strict"]
        self.assertEqual(protect(calls, links)["spacer"], set(words[2:]))

    def test_shared_owner_restores_without_reallocating_budget(self):
        words, calls, links = family(10)
        calls.append(call("repeat", T, 0))
        links.append((T, words[0], R))
        expected = dict(repeat={R}, spacer=set(words))
        self.assertEqual(protect(calls, links), expected)
        self.assertEqual(protect(calls[::-1], links[::-1]), expected)

    def test_components_and_transitive_neighbors(self):
        words = ["AAAAAAAA", "CAAAAAAA", "CCAAAAAA"]
        calls = [call("repeat", R, 0)] + [call("spacer", s, 0) for s in words]
        links = [(R, s, R) for s in words]
        self.assertEqual(protect(calls, links)["repeat"], set())
        calls.append(call("spacer", "CCCCCCCC", 0))
        links.append((R, "CCCCCCCC", R))
        self.assertEqual(protect(calls, links)["repeat"], {R})

    def test_tsv_and_mixed_types(self):
        words, calls, links = family(10)
        calls[1]["primary"] = True
        expected = protect(calls, links)
        calls[1]["primary"] = 1
        rows = [{k: str(v) for k, v in z.items()} for z in calls]
        self.assertEqual(protect(rows, links), expected)
        self.assertIn(words[0], expected["spacer"])

    def test_bad_inventory_or_links(self):
        words, calls, links = family(2)
        for extra in calls:
            with self.assertRaises(ValueError):
                protect(calls + [extra], links)
        for bad in ([], links[1:], links + [(T, words[0], T)], links + [(R, T, T)]):
            with self.assertRaises(ValueError):
                protect(calls, bad)
        for bad in ({}, {"strict": "nan"}, {"strict": 2}, {"primary": "False"}):
            with self.assertRaises(ValueError):
                protect([dict(calls[0], **bad) if bad else {}, *calls[1:]], links)


if __name__ == "__main__":
    unittest.main()
