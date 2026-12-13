#!/bin/sh
# Builds Formula-<version>.pkg, the package uploaded to the Mac App Store.
#
#   sh installer/macos/build-app-store.sh [profile.provisionprofile]
#   BUILD=0.0.12 sh installer/macos/build-app-store.sh     (another upload of the same version)
#
# Needs Xcode, the "Apple Distribution" and "Mac Installer Distribution" certificates in the
# keychain, and the Mac App Store Connect provisioning profile of the app's ID. Without a path
# the newest matching profile in Downloads is used. With no profile at all it still makes a
# package, to check the build; the App Store doesn't take that one.
# macOS may ask for the login password, to let codesign and productbuild use the certificates.
set -eu
ID="io.github.Komnin1.Formula"
HERE="$(cd "$(dirname "$0")" && pwd)"
APP_DIR="$(cd "$HERE/../.." && pwd)"
VERSION="$(sed -n 's/^version *= *"\([^"]*\)".*/\1/p' "$APP_DIR/Cargo.toml" | head -1)"
# Every upload needs a build number higher than the last one.
BUILD="${BUILD:-$VERSION}"
OUT="$HERE/Output"
WORK="$(mktemp -d /tmp/formula-store.XXXXXX)"
trap 'rm -rf "$WORK"' EXIT
APP="$WORK/Formula.app"
PB=/usr/libexec/PlistBuddy

identity() { security find-identity -v | sed -n "s/.*\"\($1: .*\)\"\$/\1/p" | head -1; }
APP_CERT="$(identity "Apple Distribution")"
PKG_CERT="$(identity "3rd Party Mac Developer Installer")"
[ -n "$APP_CERT" ] || { echo "No Apple Distribution certificate in the keychain"; exit 1; }
[ -n "$PKG_CERT" ] || { echo "No Mac Installer Distribution certificate in the keychain"; exit 1; }
TEAM="$(echo "$APP_CERT" | sed 's/.*(\(.*\))$/\1/')"

# Is this the profile of Formula's ID, for this team?
matches() {
    security cms -D -i "$1" > "$WORK/profile.plist" 2>/dev/null || return 1
    [ "$($PB -c 'Print :Entitlements:com.apple.application-identifier' "$WORK/profile.plist" 2>/dev/null)" = "$TEAM.$ID" ]
}
PROFILE="${1:-}"
if [ -n "$PROFILE" ]; then
    matches "$PROFILE" || { echo "$PROFILE is not a profile for $TEAM.$ID"; exit 1; }
else
    for p in "$HOME"/Downloads/*.provisionprofile; do
        [ -f "$p" ] && matches "$p" || continue
        if [ -z "$PROFILE" ] || [ "$p" -nt "$PROFILE" ]; then PROFILE="$p"; fi
    done
fi

APP_ONLY="$APP" sh "$HERE/build-dmg.sh"

echo "== Preparing the App Store version ($ID, build $BUILD)"
PLIST="$APP/Contents/Info.plist"
set_key() { plutil -replace "$1" "$2" "$3" "$PLIST"; }
set_key CFBundleIdentifier -string "$ID"
set_key CFBundleVersion -string "$BUILD"
set_key CFBundleSupportedPlatforms -json '["MacOSX"]'
# Formula contains no encryption, so App Store Connect needn't ask at every upload.
set_key ITSAppUsesNonExemptEncryption -bool NO
# What it was built with, as Xcode writes it.
SDK="$(xcrun --sdk macosx --show-sdk-version)"
XCODE="$(xcodebuild -version | sed -n 's/^Xcode //p')"
set_key DTPlatformName -string macosx
set_key DTPlatformVersion -string "$SDK"
set_key DTSDKName -string "macosx$SDK"
set_key DTSDKBuild -string "$(xcrun --sdk macosx --show-sdk-build-version)"
set_key DTXcode -string "$(echo "$XCODE" | awk -F. '{printf "%02d%d%d", $1, $2, $3}')"
set_key DTXcodeBuild -string "$(xcodebuild -version | sed -n 's/^Build version //p')"
set_key BuildMachineOSBuild -string "$(sw_vers -buildVersion)"
plutil -lint "$PLIST" >/dev/null

cp "$HERE/app-store.entitlements" "$WORK/entitlements.plist"
PKG="$OUT/Formula-$VERSION-AppStore.pkg"
if [ -n "$PROFILE" ]; then
    echo "Profile: $PROFILE"
    cp "$PROFILE" "$APP/Contents/embedded.provisionprofile"
    $PB -c "Add :com.apple.application-identifier string $TEAM.$ID" \
        -c "Add :com.apple.developer.team-identifier string $TEAM" "$WORK/entitlements.plist"
else
    echo "No profile for $TEAM.$ID found: this package is only for checking the build"
    PKG="$OUT/Formula-$VERSION-AppStore-no-profile.pkg"
fi

xattr -cr "$APP"
codesign --force --timestamp --sign "$APP_CERT" --entitlements "$WORK/entitlements.plist" "$APP"
codesign --verify --strict --deep "$APP"

echo "== Making the package"
mkdir -p "$OUT"
productbuild --component "$APP" /Applications --sign "$PKG_CERT" "$PKG" >/dev/null
pkgutil --check-signature "$PKG" >/dev/null
echo "== Done: $PKG"
