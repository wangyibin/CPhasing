import cooler
import h5py
import pandas as pd
import pytest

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
    assert sorted(pixels["count"].tolist()) == [1.75, 1.75, 1.75, 1.75,
                                                2.75, 2.75, 2.75, 2.75]
    # Keep the cis signal between copies while conserving the source count.
    assert result.matrix(balance=False).fetch("chrA1", "chrA2").tolist() == [
        [0, 1.75], [1.75, 0]]


@pytest.mark.parametrize("coarsen_factor,expected", [
    (1, [(0, 1, 3), (0, 4, 3), (1, 1, 2), (1, 2, 3), (1, 3, 3),
         (1, 4, 4), (2, 4, 3), (3, 4, 3), (4, 4, 2)]),
    (2, [(0, 0, 5), (0, 1, 3), (0, 2, 10), (1, 2, 3), (2, 2, 5)]),
])
def test_adjust_matrix_distributes_cis_contacts_to_trimmed_reverse_copies(
        tmp_path, coarsen_factor, expected):
    input_cool = tmp_path / "contigs.cool"
    bins = pd.DataFrame({
        "chrom": ["utgA", "utgA", "utgA"],
        "start": [0, 10, 20],
        "end": [10, 20, 30],
    })
    pixels = pd.DataFrame({
        "bin1_id": [0, 1, 1],
        "bin2_id": [1, 1, 2],
        "count": [6, 8, 12],
    })
    cooler.create_cooler(str(input_cool), bins, pixels)
    agp = tmp_path / "copies.agp"
    agp.write_text(
        "chrA1\t1\t30\t1\tW\tutgA\t1\t30\t+\n"
        "chrA2\t1\t20\t1\tW\tutgA\t11\t30\t-\n"
    )

    output = adjust_matrix(
        str(input_cool), str(agp), outprefix=tmp_path / "auto", threads=1,
        coarsen_factor=coarsen_factor)
    result = cooler.Cooler(output).pixels()[:]

    # Diagonal pixels and pixels with only one copied endpoint must also
    # retain their total count after orientation changes and bin aggregation.
    assert result["count"].sum() == 26
    assert list(result.itertuples(index=False, name=None)) == expected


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


def test_native_conversion_error_does_not_retry_in_python(tmp_path, monkeypatch):
    import click
    from cphasing import plot as plot_module

    matrix = tmp_path / "source.cool"
    _write_contig_cool(matrix)
    binary = tmp_path / "cphasing-rs"
    binary.write_text(
        "#!/bin/sh\n"
        "if [ \"$2\" = --help ]; then echo '--coarsen-factor --no-auto-copy'; exit 0; fi\n"
        "echo 'cannot write output' >&2\nexit 1\n"
    )
    binary.chmod(0o755)
    monkeypatch.setenv("CPHASING_RS", str(binary))
    with pytest.raises(click.ClickException, match="cannot write output"):
        plot_module.adjust_matrix(str(matrix), str(tmp_path / "layout.agp"),
                                  outprefix=tmp_path / "result")
    assert not (tmp_path / "result.chrom.cool").exists()


def test_unsupported_native_layout_falls_back_without_changing_copy_mode(tmp_path, monkeypatch):
    matrix = tmp_path / "source.cool"
    _write_contig_cool(matrix)
    agp = tmp_path / "copies.agp"
    agp.write_text("chrA1\t1\t20\t1\tW\tutgA\t1\t20\t+\n"
                   "chrA2\t1\t20\t1\tW\tutgA\t1\t20\t-\n"
                   "chrB\t1\t10\t1\tW\tutgB\t1\t10\t+\n")
    binary = tmp_path / "cphasing-rs"
    binary.write_text("#!/bin/sh\nif [ \"$2\" = --help ]; then "
                      "echo '--coarsen-factor --no-auto-copy'; exit 0; fi\n"
                      "echo 'unsupported pixel layout' >&2\nexit 3\n")
    binary.chmod(0o755)
    monkeypatch.setenv("CPHASING_RS", str(binary))
    output = adjust_matrix(str(matrix), str(agp), outprefix=tmp_path / "nested" / "full",
                           threads=1, auto_copy=False)
    result = cooler.Cooler(output)
    # Source counts 7 (two placements at both ends) and 11 (two at one end).
    assert result.info["sum"] == 7 * 4 + 11 * 2
