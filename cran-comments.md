## Test environments

* local: Windows 11, R 4.5.2
* win-builder: R-devel
* macOS builder: R release (macOS, arm64)

## R CMD check results

0 errors | 0 warnings | 2 notes

* "New submission". This is the first submission of the package.

* "Skipping checking HTML validation: no command 'tidy' found". This note comes
  from the maintainer's machine, where HTML Tidy is not installed, and not from
  the package itself.

## Further comments

The DOI given in the Description field, <doi:10.48550/arXiv.2301.07245>, refers
to the preprint in which the methods implemented in the package are derived.

All examples and tests run in a few seconds. The package is written entirely in
R and has no compiled code and no dependencies outside the base distribution.
