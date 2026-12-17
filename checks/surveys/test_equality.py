"""Only invented fields. Refuse malformed rows before even a frame can be converted."""

import unittest
from unittest.mock import patch
from decimal import Decimal
import numpy as np
import equality as e

HEAD = b"# opaque example\n" * 10 + e.HEADER + b"\n"


def row(key=b"TEST-X", group=b"81", **replacements):
    values = [
        b"SN:",
        key,
        group,
        b"0.12345",
        b"0.54321",
        b"0.12344",
        b"34.44444",
        b"8.56789",
        b"0.33333",
        b"0.99999",
    ]
    for pos, value in replacements.items():
        values[int(pos)] = value
    return (
        b"".join(
            t.rjust(k)
            for t, k in zip(values, (3, 16, 9, 8, 8, 8, 9, 9, 8, 11), strict=True)
        )
        + b"\n"
    )


class Equality(unittest.TestCase):
    def test_partition(self):
        b = (
            HEAD
            + row()
            + row(b"TEST-W", b"7")
            + row(group=b"7")
            + row()
            + row(b"test-x", b"451")
        )
        with patch.object(e, "Decimal", wraps=Decimal) as dec:
            a, g, z, h = e.table(b, 5)
            self.assertEqual(
                [c.args[0] for c in dec.call_args_list],
                ["0.12345"] * 5 + ["0.12344"] * 5,
            )
        np.testing.assert_array_equal(a, [0, 1, 0, 0, 2])
        np.testing.assert_array_equal(g, [0, 1, 1, 0, 2])
        self.assertEqual(z, [Decimal(".12345")] * 5)
        self.assertEqual(h, [Decimal(".12344")] * 5)

    def test_inert(self):
        # Syntactically valid changes to each opaque number must disappear.
        base = e.table(HEAD + row(), 1)
        alt = e.table(
            HEAD
            + row(
                **{
                    "4": b"9.99997",
                    "6": b"67.00001",
                    "7": b"43.00002",
                    "8": b"7.00003",
                    "9": b"8.00004",
                }
            ),
            1,
        )
        for x, y in zip(base, alt, strict=True):
            np.testing.assert_array_equal(x, y)

    def test_malformed(self):
        bad = [
            row(group=x)
            for x in (b"", b"081", b"0", b"NA", b"-9", b"1.0", b"1 4", b"1234", b"\t3")
        ]
        bad += [row(key=x) for x in (b"", b"NULL", b"-999", b"NA", b"SECRET NAME")]
        bad += [
            row(**{"6": b"4.00000", "7": b"4.00000"}),
            row(**{"4": b"1.0x123"}),
            row().replace(b"0.12344", b"       "),
            row().replace(b"SN:", b"#xx"),
            row()[:-1],
            row() + b"#\n",
            row().replace(b"0.12345 ", b" 0.12345"),
            row().replace(b"0.12344 ", b" ") + b"secret! ",
        ]
        cases = [(HEAD + row() + s, 2) for s in bad]
        cases += [
            (HEAD + row(), 2),
            (HEAD + row() * 2, 1),
            (HEAD.replace(b"CID IDSURVEY", b"IDSURVEY CID") + row(), 1),
            (HEAD.replace(b"zCMB", b"MU") + row(), 1),
            (HEAD + b"#\n" + row(), 1),
        ]
        with patch.object(e, "Decimal", side_effect=AssertionError) as trip:
            for text, n in cases:
                for reader in (e.by_span, e.by_tokens, e.table):
                    with self.assertRaisesRegex(
                        ValueError, "^projection held at [a-z_]+$"
                    ):
                        reader(text, n)
            trip.assert_not_called()

    def test_value_traps(self):
        # Prove the tripwires fire on injected calls even if a reader discards the value.
        import ast
        from pathlib import Path
        from types import SimpleNamespace
        from unittest.mock import Mock

        source = Path(e.__file__).read_text()
        permitted = {
            "len",
            "all",
            "require",
            "zip",
            "range",
            "list",
            "tuple",
            "enumerate",
            "sorted",
            "by_span",
            "by_tokens",
            "partition",
            "min",
            "Decimal",
            "np.array",
            "re.fullmatch",
            "re.finditer",
            "re.sub",
            "io.BytesIO",
        }
        methods = {
            "strip",
            "get",
            "readline",
            "startswith",
            "split",
            "pop",
            "append",
            "lstrip",
            "upper",
            "setdefault",
            "end",
            "isdigit",
            "partition",
            "decode",
        }
        for node in ast.parse(source).body:
            if isinstance(node, ast.FunctionDef) and node.name in (
                "by_span",
                "by_tokens",
                "table",
                "partition",
            ):
                for c in ast.walk(node):
                    if not isinstance(c, ast.Call):
                        continue
                    self.assertTrue(
                        ast.unparse(c.func) in permitted
                        or (
                            isinstance(c.func, ast.Attribute) and c.func.attr in methods
                        ),
                        ast.unparse(c.func),
                    )

        def attempt(code):
            space = {}
            exec(compile(code, "synthetic-reader", "exec"), space)
            bad = Mock(side_effect=AssertionError("forbidden conversion"))

            def number(s):
                if s not in ("0.12345", "0.12344"):
                    return bad(s)
                return Decimal(s)

            def array(t):
                if not isinstance(t, tuple) or not all(type(x) is int for x in t):
                    return bad(t)
                return np.array(t)

            space.update(
                int=bad,
                float=bad,
                complex=bad,
                Decimal=number,
                np=SimpleNamespace(
                    array=array, asarray=bad, fromstring=bad, loadtxt=bad
                ),
            )
            try:
                space["table"](HEAD + row(), 1)
            except ValueError:
                self.assertTrue(bad.called)
            return bad.call_count

        self.assertEqual(attempt(source), 0)
        for prefix, word in [
            ("raw.append((parts[1]", "parts"),
            ("names.append(w[1])", "w"),
        ]:
            for call in [
                "int(@[2])",
                "float(@[7])",
                "Decimal(@[6].decode())",
                "np.asarray(@[4])",
                "np.array(@[9])",
            ]:
                edited = source.replace(
                    prefix, call.replace("@", word) + "\n        " + prefix
                )
                self.assertEqual(attempt(edited), 1, (prefix, call))

    def test_identity(self):
        with patch.object(e, "Decimal", side_effect=AssertionError) as trip:
            for col in ("3", "5"):
                self.assertRaises(
                    ValueError,
                    e.table,
                    HEAD + row() + row(group=b"2", **{col: b"0.12340"}),
                    2,
                )
            with patch.object(e, "partition", return_value=[0, 0]):
                self.assertRaises(
                    ValueError, e.table, HEAD + row() + row(b"Y", b"7"), 2
                )
            trip.assert_not_called()
        with patch.object(e, "table") as read:
            self.assertRaises(ValueError, e.project, HEAD + row(), b"")
            read.assert_not_called()


if __name__ == "__main__":
    unittest.main()
