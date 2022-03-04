#!/bin/sh
PKGCLASS=au.csiro.JamesGunning.seismicfaciesinverter

cat copyright.txt >| VersionNumber.java
echo "package $PKGCLASS;" >> VersionNumber.java
echo "public final class VersionNumber" >> VersionNumber.java
echo "{ public static String versionNumber=\"`date '+%D'`\";}" >> VersionNumber.java

javac -verbose -deprecation   -target 1.5 VersionNumber.java

