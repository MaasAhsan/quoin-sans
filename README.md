# Quoin Sans

![The word Quoin in large black letters on orange, above sample characters in coloured tiles and the six weights from Light to ExtraBold](docs/showcase.png)

A business sans-serif that is round on one diagonal and square on the other. Curves are round at top left and bottom right, and square at the other two corners. A Turn axis sets how strong that cut is.

## Fonts

| Folder | Contents |
|---|---|
| `fonts/otf` | 12 desktop fonts. Install these for most apps. |
| `fonts/ttf` | The same 12 fonts as TrueType |
| `fonts/variable` | One file with both axes |
| `fonts/web` | WOFF2 versions for websites |

**Quoin Sans** (Turn 50) is for everyday text. **Quoin Display** (Turn 100) is for headlines. Each has six weights: Light, Regular, Medium, SemiBold, Bold and ExtraBold.

## Variable axes

| Axis | Tag | Range | Default |
|---|---|---|---|
| Weight | `wght` | 300 to 800 | 400 |
| Turn | `TURN` | 0 to 100 | 50 |

```css
@font-face {
  font-family: "Quoin Sans";
  src: url("QuoinSans-Variable.woff2") format("woff2");
  font-weight: 300 800;
}
h1 { font-variation-settings: "TURN" 100; }
```

## OpenType features

- `calt`: `->` and `<-` become arrows. On by default.
- `ss01`: single-storey a.
- `ss02`: trend arrows. A plus or minus before a number becomes an up or down arrow. Ranges such as 10-20 are left alone.

All digits share one width, so columns of figures line up.

## Coverage

395 glyphs: Latin letters and accents for most Western and Central European languages, currency signs, fractions, superscripts and arrows. There are no italics, Greek or Cyrillic.

## Build from source

The letters are drawn in code in `build.py`. Needs Python 3.

```bash
pip install -r requirements.txt
```

```bash
bash make.sh
```

```bash
python3 page.py
```

The last command rebuilds `specimen.html`, a page for testing the font. Open it in a browser.

## License

The fonts are licensed under the [SIL Open Font License 1.1](OFL.txt). You can use, change and share them, including in commercial work. You can't sell the font files on their own, and modified versions must keep this license.
