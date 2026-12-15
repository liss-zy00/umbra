from src.pipeline.aggregation.readme_builder import build_readme_manual, build_software_guide


def test_readme_mentions_magnetic_pressure():
    text = build_readme_manual()
    assert "magnetic_pressure_acceleration" in text
    assert "python src/main.py" in text


def test_software_guide_links_resolve_from_docs_folder():
    text = build_software_guide()
    assert "](theory/EG_MODEL_THEORY_EN.md)" in text
    assert "](docs/" not in text
    assert "](../sources/)" in text
