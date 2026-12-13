# Translating Formula

`formula.pot` lists every text of the user interface. A translation is a copy of it, named
after the language's code (`de.po`, `fr.po`, `pt-BR.po`, `zh-CN.po`…), with the translations
filled in. A text without a translation is shown in English, so a translation can be
unfinished.

## Translating

1. Open `formula.pot` in a translation program such as [Poedit](https://poedit.net) and create
   a translation from it, or copy it to `<code>.po` and fill in the `msgstr` lines in a text
   editor.
2. Try it in the program as you go: start Formula with the path of your file in the
   environment variable `FORMULA_LANG`. Nothing has to be built.

   macOS:

   ```sh
   FORMULA_LANG=/full/path/to/de.po /Applications/Formula.app/Contents/MacOS/formula
   ```

   Linux:

   ```sh
   FORMULA_LANG=/full/path/to/de.po formula
   ```

   Faults in the file (a missing `{}`, for example) are written to the terminal.

### What to keep

- `{}`, `{:.2}` and the like stand for a number or a name and must all stay. If the order
  changes in your language, number them: `{2}` is the second value, `{1}` the first. The
  decimals are taken from the English text.
- `⌘`, `⇧` and `⌥` are keys. On Windows and Linux Formula replaces them with Ctrl, Shift and Alt.
- `\n` is a new line.
- A space at the start or end of a text belongs to it.

### Texts with a number

They come with two English forms, `{} atom` and `{} atoms`. Give as many forms as your
language has, in gettext's usual order: one for Japanese and Chinese, two for German and
French, three for Russian and Polish.

### Same word, two meanings

`msgctxt` tells them apart: "Group" with the context `verb` is the command that groups
objects, and "Group" without one is the heading of a table of chemical groups.

### Abbreviations and units

They are in the list too, as many languages have their own: NMR is ЯМР in Russian, DNA is ADN
in French, ppm is м.д. in Russian. Leave the line empty if yours uses the English one.

### Names of compounds and elements

Elements, amino acids, sugars and the other templates are in the list. Sugar rings are put
together from two texts: "Gluco" and "{}pyranose" give glucopyranose, so translate the first
as it stands at the start of the name.

### What stays English

The program's name, Formula, in every language and alphabet ("Quit Formula" is "Завершить
Formula"). Four texts use the word for a chemical formula instead, and those are translated:
"Formula", "Formula" with the context `text style`, "Formula:" and "Plain / Bold / Italic /
Formula text".

Names that Formula reads, names of journal styles, and everything that leaves the program: text
pasted into a drawing, reports, NMR lists, pictures and files.

Names that Formula works out from a structure are English too, unless the user chooses
View ▸ Compound Names in This Language. That command appears for the languages in
`GRAMMARS` in `src/localname.rs`: German, French, Spanish, Brazilian Portuguese,
Russian, Chinese, Japanese and Korean.
These names don't come from the .po file. German, French, Spanish and Portuguese share one table
of words, `src/localname_latin.txt`, which can be corrected in any text editor; their rules are in
`src/localname_latin.rs`. Japanese and Korean share `src/localname_asia.txt` and
`src/localname_asia.rs` in the same way, and Chinese has
`src/localname_zh.txt` and `src/localname_zh.rs`. Russian is in `src/localname_ru.rs` and `src/localname_ru_common.rs`.

## Adding a language to the program

1. Put the file in this folder.
2. Add one line to `LANGUAGES` in `src/lang.rs`: the code, the language's own name, and the file.
3. If the language has other plural forms than those in `plural_forms` and `plural_form` in
   `src/lang.rs`, add them there.
4. Run `cargo test --release`. It checks that every translation fits its English text.

Formula starts in English, and View ▸ Language lets people choose the new language. It warns
them that no native speaker has checked the translation. Once one has, add the language's code to
`CHECKED` in `src/lang.rs`, and the warning no longer comes up.

"Switch to English UI" in the View menu stays English in every language, for people who can't
read the language in use. It is not in the list of texts.

## Changing texts in the program

- Wrap a text in `tr("…")`. Use `trf!("Opened {}", name)` for one with values,
  `trn!(n, "{} atom", "{} atoms", n)` for one with a number, `trc("context", "…")` for a word
  with two meanings, and `txt!("…")` in a table whose texts are translated where they are shown.
- Write whole sentences; don't join them from pieces.
- Then write the list anew:

  ```sh
  FORMULA_WRITE_TEXTS=1 cargo test --release list_of_texts
  ```

  Bring each translation up to date from it as well: in Poedit, Translation ▸ Update from POT
  File, or `msgmerge --update --no-fuzzy-matching lang/ru.po lang/formula.pot`.

  The tests fail if the list is out of date or a text of the interface isn't marked.
- `FORMULA_LANG=test` shows every marked text as `[Öpèñ]`. Plain English on the screen is a
  text that was missed, and a missing bracket is one that doesn't fit its place.
