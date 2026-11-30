import math
import struct
from pathlib import Path
from tempfile import TemporaryDirectory

import ggca


def check_correlation():
    with TemporaryDirectory() as directory:
        path = Path(directory) / "input.tsv"
        path.write_text("id\ts1\ts2\ts3\ts4\ngene\t1\t2\t3\t4\n", encoding="utf-8")
        args = (
            str(path),
            str(path),
            ggca.CorrelationMethod.Pearson,
            0.5,
            1,
            ggca.AdjustmentMethod.Bonferroni,
            True,
            False,
        )
        results, reported, evaluated = ggca.correlate(*args, scratch_dir=directory)
        assert (len(results), reported, evaluated) == (1, 1, 1)
        assert (results[0].gene, results[0].gem) == ("gene", "gene")
        assert math.isclose(results[0].correlation, 1.0)

        streamed = []
        assert ggca.correlate_stream(*args, streamed.append, scratch_dir=directory) == (1, 1)
        assert [row.__getstate__() for row in streamed] == [results[0].__getstate__()]


def check_legacy_state():
    # The bincode 1 state stores strings with a u64 length and options with a one-byte tag.
    state = (
        struct.pack("<Q4s", 4, b"gene"),
        struct.pack("<Q3s", 3, b"gem"),
        b"\x00",
        struct.pack("<Bd", 1, 0.75),
        b"\x00",
        struct.pack("<Bd", 1, 0.125),
    )
    result = ggca.CorResult("", "")
    result.__setstate__(state)
    assert (result.gene, result.gem, result.cpg_site_id) == ("gene", "gem", None)
    assert (result.correlation, result.p_value, result.adjusted_p_value) == (0.75, None, 0.125)
    assert result.__getstate__() == state


if __name__ == "__main__":
    check_correlation()
    check_legacy_state()
