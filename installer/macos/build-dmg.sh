#!/bin/sh
# Builds Formula.app and the disk image Formula-<version>.dmg on a Mac.
#
#   sh app/installer/macos/build-dmg.sh
#
# Needs Rust (https://rustup.rs) and the tools that come with macOS (hdiutil, codesign, lipo);
# Xcode, if installed, is used to compile the app icon. The app runs on Apple-silicon and Intel Macs (macOS 11 or newer) when the
# Intel target is installed (`rustup target add x86_64-apple-darwin`); otherwise only on the
# kind of Mac it is built on. The finished image is written to the Output folder here.
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"
APP_DIR="$(cd "$HERE/../.." && pwd)"
VERSION="$(sed -n 's/^version *= *"\([^"]*\)".*/\1/p' "$APP_DIR/Cargo.toml" | head -1)"
NAME="Formula"
OUT="$HERE/Output"
# Assembled in a temporary folder: folders synced by iCloud (like Documents) add Finder
# attributes that code signing refuses.
WORK="$(mktemp -d /tmp/formula-dmg.XXXXXX)"
trap 'rm -rf "$WORK"' EXIT
BUNDLE="$WORK/$NAME.app"

echo "== Building $NAME $VERSION"
cd "$APP_DIR"
export MACOSX_DEPLOYMENT_TARGET=11.0
targets=""
TARGET_DIR="${CARGO_TARGET_DIR:-target}"
for t in aarch64-apple-darwin x86_64-apple-darwin; do
    if rustup target list --installed | grep -qx "$t"; then
        # WINIT: the window library's source to use instead of the published one (build-app-store.sh).
        if [ -n "${WINIT:-}" ]; then
            cargo build --release --target "$t" --config "patch.crates-io.winit.path=\"$WINIT\""
        else
            cargo build --release --target "$t"
        fi
        targets="$targets $TARGET_DIR/$t/release/formula"
    fi
done
[ -n "$targets" ] || { echo "No Mac build target installed (rustup target add aarch64-apple-darwin)"; exit 1; }

echo "== Making $NAME.app"
rm -rf "$WORK"
mkdir -p "$BUNDLE/Contents/MacOS" "$BUNDLE/Contents/Resources"
# shellcheck disable=SC2086
lipo -create $targets -output "$BUNDLE/Contents/MacOS/formula"
lipo -info "$BUNDLE/Contents/MacOS/formula"

# App icon: the Icon Composer file Formula.icon (drawn by tools/make_icon.py), compiled into
# Assets.car (the Liquid Glass icon of macOS 26 and newer, with its dark, clear and tinted looks)
# and Formula.icns (the icon of older macOS). Compiling needs Xcode's actool; without Xcode the
# copies compiled last time (in icon-compiled) are used.
if xcrun --find actool >/dev/null 2>&1; then
    mkdir -p "$HERE/icon-compiled"
    xcrun actool "$HERE/Formula.icon" --compile "$HERE/icon-compiled" --app-icon Formula \
        --platform macosx --minimum-deployment-target 11.0 --target-device mac \
        --output-partial-info-plist "$WORK/icon.plist" --errors --warnings >/dev/null
else
    echo "Xcode's actool not found: using the icon compiled before (installer/macos/icon-compiled)"
fi
cp "$HERE/icon-compiled/Assets.car" "$HERE/icon-compiled/Formula.icns" "$BUNDLE/Contents/Resources/"

# The interface languages (lang/*.po), so that the system's own windows follow them too.
LANGUAGES="<string>en</string>"
for po in "$APP_DIR"/lang/*.po; do
    if [ -f "$po" ]; then
        # macOS calls Simplified Chinese zh-Hans.
        LANGUAGES="$LANGUAGES<string>$(basename "$po" .po | sed 's/^zh-CN$/zh-Hans/')</string>"
    fi
done

cat > "$BUNDLE/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key><string>$NAME</string>
    <key>CFBundleDisplayName</key><string>$NAME</string>
    <key>CFBundleIdentifier</key><string>org.formula.editor</string>
    <key>CFBundleExecutable</key><string>formula</string>
    <key>CFBundleIconFile</key><string>Formula</string>
    <key>CFBundleIconName</key><string>Formula</string>
    <key>CFBundlePackageType</key><string>APPL</string>
    <key>CFBundleShortVersionString</key><string>$VERSION</string>
    <key>CFBundleVersion</key><string>$VERSION</string>
    <key>CFBundleInfoDictionaryVersion</key><string>6.0</string>
    <key>CFBundleDevelopmentRegion</key><string>en</string>
    <key>CFBundleLocalizations</key><array>$LANGUAGES</array>
    <key>LSMinimumSystemVersion</key><string>11.0</string>
    <key>LSApplicationCategoryType</key><string>public.app-category.education</string>
    <key>NSHighResolutionCapable</key><true/>
    <key>CFBundleDocumentTypes</key>
    <array>
        <dict>
            <key>CFBundleTypeName</key><string>ChemDraw Drawing</string>
            <key>CFBundleTypeRole</key><string>Editor</string>
            <key>LSHandlerRank</key><string>Alternate</string>
            <key>LSItemContentTypes</key>
            <array><string>com.revvity.cdx</string><string>com.perkinelmer.cdx</string><string>com.cambridgesoft.cdx</string></array>
        </dict>
        <dict>
            <key>CFBundleTypeName</key><string>ChemDraw XML Drawing</string>
            <key>CFBundleTypeRole</key><string>Editor</string>
            <key>LSHandlerRank</key><string>Alternate</string>
            <key>LSItemContentTypes</key>
            <array><string>com.revvity.cdxml</string><string>com.perkinelmer.cdxml</string><string>com.cambridgesoft.cdxml</string></array>
        </dict>
        <dict>
            <key>CFBundleTypeName</key><string>ChemDraw Template</string>
            <key>CFBundleTypeRole</key><string>Viewer</string>
            <key>LSHandlerRank</key><string>Alternate</string>
            <key>LSItemContentTypes</key>
            <array><string>com.revvity.ctp</string><string>com.perkinelmer.ctp</string><string>com.cambridgesoft.ctp</string></array>
        </dict>
        <dict>
            <key>CFBundleTypeName</key><string>MDL Molfile</string>
            <key>CFBundleTypeRole</key><string>Editor</string>
            <key>LSHandlerRank</key><string>Alternate</string>
            <key>LSItemContentTypes</key>
            <array><string>com.mdli.molfile</string><string>com.revvity.external.mdl3000</string></array>
        </dict>
        <dict>
            <key>CFBundleTypeName</key><string>Chemical structure file</string>
            <key>CFBundleTypeRole</key><string>Viewer</string>
            <key>LSHandlerRank</key><string>Alternate</string>
            <key>LSItemContentTypes</key>
            <array><string>com.mdli.sketchfile</string><string>com.revvity.external.sdf3</string><string>com.revvity.external.rxn</string><string>com.revvity.external.rxn3</string><string>com.revvity.external.cml</string><string>org.opensmiles.smiles</string></array>
        </dict>
    </array>
    <key>UTImportedTypeDeclarations</key>
    <array>
        <dict>
            <key>UTTypeIdentifier</key><string>com.cambridgesoft.cdx</string>
            <key>UTTypeDescription</key><string>ChemDraw Drawing</string>
            <key>UTTypeConformsTo</key><array><string>public.data</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>cdx</string></array></dict>
        </dict>
        <dict>
            <key>UTTypeIdentifier</key><string>com.cambridgesoft.cdxml</string>
            <key>UTTypeDescription</key><string>ChemDraw XML Drawing</string>
            <key>UTTypeConformsTo</key><array><string>public.xml</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>cdxml</string></array></dict>
        </dict>
        <dict>
            <key>UTTypeIdentifier</key><string>com.cambridgesoft.ctp</string>
            <key>UTTypeDescription</key><string>ChemDraw Template</string>
            <key>UTTypeConformsTo</key><array><string>public.data</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>ctp</string></array></dict>
        </dict>
        <dict>
            <key>UTTypeIdentifier</key><string>com.mdli.molfile</string>
            <key>UTTypeDescription</key><string>MDL Molfile</string>
            <key>UTTypeConformsTo</key><array><string>public.text</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>mol</string></array></dict>
        </dict>
        <dict>
            <key>UTTypeIdentifier</key><string>com.mdli.sketchfile</string>
            <key>UTTypeDescription</key><string>MDL SDfile</string>
            <key>UTTypeConformsTo</key><array><string>public.text</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>sdf</string><string>sd</string></array></dict>
        </dict>
        <dict>
            <key>UTTypeIdentifier</key><string>com.revvity.external.rxn</string>
            <key>UTTypeDescription</key><string>Reaction Molfile</string>
            <key>UTTypeConformsTo</key><array><string>public.text</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>rxn</string></array></dict>
        </dict>
        <dict>
            <key>UTTypeIdentifier</key><string>com.revvity.external.cml</string>
            <key>UTTypeDescription</key><string>Chemical Markup Language</string>
            <key>UTTypeConformsTo</key><array><string>public.text</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>cml</string></array></dict>
        </dict>
        <dict>
            <key>UTTypeIdentifier</key><string>org.opensmiles.smiles</string>
            <key>UTTypeDescription</key><string>SMILES</string>
            <key>UTTypeConformsTo</key><array><string>public.text</string></array>
            <key>UTTypeTagSpecification</key><dict><key>public.filename-extension</key><array><string>smi</string></array></dict>
        </dict>
    </array>
    <key>NSHumanReadableCopyright</key><string>Copyright © Arkadiy Bazhin. MIT License.</string>
</dict>
</plist>
PLIST
plutil -lint "$BUNDLE/Contents/Info.plist" >/dev/null
cp "$APP_DIR/LICENSE" "$BUNDLE/Contents/Resources/LICENSE.txt"
cp "$APP_DIR/THIRD-PARTY.md" "$BUNDLE/Contents/Resources/THIRD-PARTY.txt"
cp "$APP_DIR/THIRD-PARTY-LICENSES.txt" "$BUNDLE/Contents/Resources/"
cp "$APP_DIR/NMR-DATA-SOURCES.txt" "$BUNDLE/Contents/Resources/"

# build-app-store.sh takes the app from here and signs it itself.
if [ -n "${APP_ONLY:-}" ]; then
    ditto "$BUNDLE" "$APP_ONLY"
    exit 0
fi

# Ad-hoc signature: required to run on Apple silicon. It is not a paid Developer ID, so the
# first start needs right-click ▸ Open (see README.md).
xattr -cr "$BUNDLE"
codesign --force --deep --sign - "$BUNDLE"
codesign --verify --deep "$BUNDLE"

echo "== Making the disk image"
STAGE="$WORK/dmg"
mkdir -p "$STAGE"
cp -R "$BUNDLE" "$STAGE/"
ln -s /Applications "$STAGE/Applications"
DMG="$OUT/$NAME-$VERSION.dmg"
mkdir -p "$OUT"
rm -f "$DMG"
hdiutil create -volname "$NAME $VERSION" -srcfolder "$STAGE" -fs HFS+ -format UDZO -ov "$DMG" >/dev/null
hdiutil verify "$DMG" >/dev/null
echo "== Done: $DMG"
