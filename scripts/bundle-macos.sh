#!/usr/bin/env bash
# Build Structura.app (macOS bundle) into target/release/bundle/.
set -euo pipefail
cd "$(dirname "$0")/.."
cargo build --release -p structura-app
APP=target/release/bundle/Structura.app
rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
cp target/release/structura "$APP/Contents/MacOS/structura"
cp assets/Structura.icns "$APP/Contents/Resources/Structura.icns"
VERSION=$(grep -m1 '^version' Cargo.toml | cut -d'"' -f2)
cat > "$APP/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
  <key>CFBundleName</key><string>Structura</string>
  <key>CFBundleDisplayName</key><string>Structura</string>
  <key>CFBundleIdentifier</key><string>org.structura.app</string>
  <key>CFBundleExecutable</key><string>structura</string>
  <key>CFBundleIconFile</key><string>Structura</string>
  <key>CFBundlePackageType</key><string>APPL</string>
  <key>CFBundleVersion</key><string>${VERSION}</string>
  <key>CFBundleShortVersionString</key><string>${VERSION}</string>
  <key>NSHighResolutionCapable</key><true/>
  <key>LSMinimumSystemVersion</key><string>11.0</string>
  <key>CFBundleDevelopmentRegion</key><string>en</string>
  <key>CFBundleLocalizations</key><array><string>en</string><string>fr</string><string>es</string></array>
</dict></plist>
PLIST
codesign --force --deep -s - "$APP" 2>/dev/null || true
echo "Built $APP"
