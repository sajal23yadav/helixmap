#!/usr/bin/env bash
# Builds target/helixmap.jar with only a JDK 21+. "./build.sh test" also runs the JUnit 5 tests (apt install junit5).
set -euo pipefail
cd "$(dirname "$0")"; rm -rf target; mkdir -p target/classes target/test
javac --release 21 -Xlint:all -d target/classes src/helixmap/*.java
jar --create --file target/helixmap.jar --main-class helixmap.Main -C target/classes .
if [[ "${1:-}" == test ]]; then
  J=${JUNIT_DIR:-/usr/share/java}
  CP=$(ls "$J"/{junit-jupiter,junit-jupiter-api,junit-jupiter-engine,junit-jupiter-params,junit-platform-commons,junit-platform-engine,junit-platform-launcher,junit-platform-console,junit-platform-reporting,opentest4j,opentest4j-reporting-events,apiguardian-api,picocli,univocity-parsers}.jar 2>/dev/null | paste -sd:)
  javac --release 21 -d target/test -cp "target/classes:$CP" test/helixmap/*.java
  java -cp "target/classes:target/test:$CP" org.junit.platform.console.ConsoleLauncher --scan-classpath target/test --disable-banner --disable-ansi-colors 2>/dev/null
fi
