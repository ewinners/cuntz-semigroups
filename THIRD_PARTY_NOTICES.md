# Third-party material and embedded fonts

The original project material remains governed by [LICENSE_SCOPE.md](LICENSE_SCOPE.md) and the approved CC BY 4.0 grant. The notices here identify third-party material physically distributed with the edition. They do not relicense that material or change the project's attribution, methodology or mathematical claims.

## Distribution inventory

The publication edition distributes editable project manuscripts, project verification programs and mathematical inputs, compiled manuscript PDFs, and three mathematical diagram PDFs. Cited journal articles and preprints are linked as literature; their full documents are not bundled. TeX, Python, Node.js, PyMuPDF, NumPy and other installed build dependencies are not vendored in this repository.

The three diagrams are the retained project figures `nonmonotone_sweep.pdf`, `bypass_path.pdf` and `rectangular_bypass_graph.pdf` in the corresponding directories under `notes/explicit-comparison-models/`. Their content is identified in the accompanying manuscript figure captions. They were produced with Matplotlib; fonts within these figures retain their own terms.

## LaTeX template boilerplate

Some LaTeX preambles retain Pandoc default-template boilerplate, identifiable from the generated preamble and `LaTeX via pandoc` creator metadata. Pandoc templates are dual-licensed under GPL version 2 or later and, at the recipient's option, the BSD 3-clause license. The BSD alternative applies to the included template portions; it does not change the license of original mathematical content. The [upstream template README and complete BSD notice](docs/licenses/Pandoc-Templates-BSD.md) are retained verbatim. The current [Pandoc copyright statement](https://github.com/jgm/pandoc/blob/main/COPYRIGHT) identifies template Copyright (c) 2014--2024 John MacFarlane; the preserved template README also carries its original 2014--2019 notice. Source: [Pandoc templates](https://github.com/jgm/pandoc-templates/blob/master/README.markdown).

## Fonts embedded in PDFs

Noto Serif, Noto Sans, Noto Sans Math, Noto Sans Canadian Aboriginal, Noto Sans Symbols and Noto Sans Symbols 2 are distributed inside PDF documents as embedded subsets under the SIL Open Font License 1.1. The used font files identify Google LLC or Google Inc. as copyright holder (2015-2021 for Noto Serif and Noto Sans, 2018 for Noto Sans Math, 2018-2022 for Noto Sans Canadian Aboriginal, 2016 for Noto Sans Symbols, and 2017 for Noto Sans Symbols 2). The [upstream Noto copyright and license](docs/licenses/Noto-Fonts.txt) is retained. Source: [Noto Fonts](https://github.com/notofonts/noto-fonts/blob/main/LICENSE).

The Type 1 Computer Modern and AMS mathematical fonts identify Copyright (c) 1997, 2009 American Mathematical Society and their reserved font names. Their [complete upstream notice and SIL OFL 1.1 license](docs/licenses/AMS-Computer-Modern-Fonts.txt) are retained. Source: [AMSFonts distribution](https://ctan.org/tex-archive/fonts/amsfonts).

The SIL OFL permits embedded fonts and font subsets in documents; the document itself does not become licensed under the OFL. The [official embedding explanation](https://openfontlicense.org/ofl-faq/) addresses this distinction in questions 1.10-1.15.

Latin Modern Roman, Latin Modern Sans and Latin Modern Math are embedded under the [GUST Font License](docs/licenses/GUST-Font-License.txt), which incorporates [LPPL 1.3c](docs/licenses/LPPL-1.3c.txt). The installed Latin Modern text font notices identify Copyright 2003, 2009 B. Jackowski and J. M. Nowacki, on behalf of TeX users groups. Latin Modern Math identifies Copyright 2012-2014 B. Jackowski, P. Strzelczyk and P. Pianowski, on behalf of TeX users groups. The font projects provide the original distributions at [Latin Modern](https://www.gust.org.pl/projects/e-foundry/latin-modern) and [Latin Modern Math](https://www.gust.org.pl/projects/e-foundry/lm-math). Ordinary document embedding is not a relicensing of the font software; an extracted font remains subject to its own terms.

DejaVu Sans, DejaVu Sans Oblique and DejaVu Sans Mono (including bold variants) are embedded under the Bitstream Vera permission notice and, where applicable, the Arev permission notice. DejaVu changes are in the public domain. The [complete upstream DejaVu font notices](docs/licenses/DejaVu-Fonts.txt) are supplied, including the copyright, trademark, redistribution, naming and warranty terms. Source: [DejaVu Fonts license](https://dejavu-fonts.github.io/License.html). Some Matplotlib figure font subsets preserve copyright metadata but omit the full permission text; the accompanying notice supplies that text. Retain these applicable font notices with distributions of the collection and its figures. Additional family notices in the unchanged upstream license file do not imply that those font families are embedded here.

## License texts

The Creative Commons legal text in `LICENSE` is identified in `LICENSE_SCOPE.md` as reproduced from the SPDX license-list project. It grants the stated rights only for original project material to the extent the licensor holds them. The font license texts in `docs/licenses/` are reproduced from their named upstream sources without modifying their legal terms. Literature attribution does not grant redistribution rights to the cited documents.
