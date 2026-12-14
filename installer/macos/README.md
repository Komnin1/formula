# Mac disk image for Formula

A .dmg can only be made on a Mac (it needs Apple's `hdiutil`, `codesign` and `lipo`). Everything
needed to build it is in the source package `Formula-<version>-source.zip` (in `app/dist`), or in the `app` folder itself.

## Build it (about 10 minutes the first time)

1. Copy `Formula-<version>-source.zip` to the Mac and double-click it to unpack it.
2. Open **Terminal** (Applications ▸ Utilities), type `bash ` (with a space at the end), drag
   the file `installer/macos/build-on-mac.command` from the unpacked folder into the Terminal
   window, and press Return.
3. The first time it may ask to install Apple's command-line tools and Rust; answer yes, and
   run step 2 again if it asks you to.
4. When it finishes, Finder opens `installer/macos/Output` with `Formula-<version>.dmg`.

The script works from any folder, including iCloud Drive.

## Install it

- **What's inside:** `Formula.app` and a shortcut to Applications. Open the .dmg and drag
  Formula onto Applications.
- **Macs it runs on:** Apple-silicon and Intel Macs with macOS 11 (Big Sur) or newer. The
  script adds both build targets, so the app is universal.
- **First start:** the app is signed only by the Mac that built it (ad-hoc), not with a paid
  Apple Developer ID, so macOS may say it "cannot be opened" or "cannot be verified".
  Right-click (or Control-click) Formula in Applications, choose *Open*, then *Open* again.
  After that it starts normally. On another Mac, if macOS still refuses, go to System
  Settings ▸ Privacy & Security and click *Open Anyway*.

## Mac App Store version

`sh installer/macos/build-app-store.sh` makes `Output/Formula-<version>-AppStore.pkg`, the
package to upload with Apple's Transporter app. It is the same program, signed for the App
Store and run in Apple's sandbox, with the ID `io.github.Komnin1.Formula`.

It needs Xcode, the *Apple Distribution* and *Mac Installer Distribution* certificates in the
keychain, and the *Mac App Store Connect* provisioning profile for that ID in Downloads (or give
its path after the command). Don't put the profile in this folder: it isn't meant to be public.
The script builds with a copy of the window library in which undocumented mouse pointers are
replaced by Apple's public ones (`winit-public-only.patch`), and stops if anything undocumented is
left in the program.
To upload the same version again, give a higher build number: `BUILD=0.0.12 sh …`.

## Files

- `build-app-store.sh`, `app-store.entitlements`: the App Store package and what its app may do.
- `winit-public-only.patch`: the change to the window library for the App Store package.
- `build-on-mac.command`: installs what's missing, then runs `build-dmg.sh`.
- `build-dmg.sh`: builds `Formula.app` and the disk image. The version comes from
  `Cargo.toml`.
- `Formula.icon`: the app icon as an Icon Composer file (a blue background and the azulene
  drawing as a white vector layer), written by `tools/make_icon.py`. It follows Apple's rules
  for macOS 26 icons: macOS adds the rounded shape, Liquid Glass and the dark, clear and tinted
  looks. Open it in Icon Composer (comes with Xcode) to preview or adjust it.
- `icon-compiled/`: `Formula.icon` compiled by Xcode's `actool` into `Assets.car` (macOS 26
  and newer) and `Formula.icns` (older macOS). `build-dmg.sh` recompiles it when Xcode is
  installed and uses these copies when it isn't.
