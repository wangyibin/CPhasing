import cooler
import h5py
import pandas as pd

from cphasing.plot import adjust_matrix


def _assert_default_compression(path):
    with h5py.File(path, "r") as handle:
        for name in ("bin1_id", "bin2_id", "count"):
            dataset = handle[f"pixels/{name}"]
            assert dataset.compression == "gzip"
            assert dataset.compression_opts == 6


def _write_contig_cool(path):
    bins = pd.DataFrame({
        "chrom": ["utgA", "utgA", "utgB"],
        "start": [0, 10, 0],
        "end": [10, 20, 10],
    })
    pixels = pd.DataFrame({
        "bin1_id": [0, 0],
        "bin2_id": [1, 2],
        "count": [7, 11],
    })
    cooler.create_cooler(str(path), bins, pixels)


def _write_duplicated_agp(path):
    path.write_text(
        "chrA1\t1\t20\t1\tW\tutgA\t1\t20\t+\n"
        "chrA2\t1\t20\t1\tW\tutgA\t1\t20\t+\n"
        "chrB1\t1\t10\t1\tW\tutgB\t1\t10\t+\n"
        "chrB2\t1\t10\t1\tW\tutgB\t1\t10\t+\n"
    )


def test_adjust_matrix_distributes_signal_across_agp_copies_by_default(tmp_path):
    input_cool = tmp_path / "contigs.cool"
    agp = tmp_path / "copies.agp"
    _write_contig_cool(input_cool)
    _write_duplicated_agp(agp)

    output = adjust_matrix(
        str(input_cool), str(agp), outprefix=tmp_path / "auto", threads=1)
    result = cooler.Cooler(output)
    pixels = result.pixels()[:]
    _assert_default_compression(output)

    assert pixels["count"].sum() == 18
    assert sorted(pixels["count"].tolist()) == [2.75, 2.75, 2.75, 2.75,
                                                3.5, 3.5]
    # The utgA cis contact is assigned to each copy, not between copies.
    assert not ((pixels["bin1_id"] < 2) &
                pixels["bin2_id"].between(2, 3)).any()


def test_adjust_matrix_can_disable_agp_copy_distribution(tmp_path):
    input_cool = tmp_path / "contigs.cool"
    agp = tmp_path / "copies.agp"
    _write_contig_cool(input_cool)
    _write_duplicated_agp(agp)

    output = adjust_matrix(
        str(input_cool), str(agp), outprefix=tmp_path / "disabled", threads=1,
        auto_copy=False)
    pixels = cooler.Cooler(output).pixels()[:]
    _assert_default_compression(output)

    assert pixels["count"].sum() == 72
