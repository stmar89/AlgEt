This is the list of steps to do in order to submit/update the package in magma
It assumes that my own fork of the Magma-package repository has been cloned in
~/Magma-Maths-package
and that the AlgEt package is in
~/AlgEt

-) Make sure that the licence headers are up to date: every .m file listed in spec, specMod and
   specMtrx carries the full MIT licence, with the copyright years 2022-<year of the release>.
   Run, with the year of the release:
    magma -b year:=<year of the release> ~/AlgEt/dev/magma_script_update_licence.txt
   It rewrites the header of every file listed in the three specs (a second run changes only the
   year). If it stops with an error (a file without a header), no file is written, but magma -b
   still exits with status 0: read its output. Commit the new headers before copying the files.
-) Run the following commands
    cp ~/AlgEt/AlgEtQ/*.m ~/Magma-Maths-package/package/Ring/AlgEtQ/
-) Make sure that 
    ~/Magma-Maths-package/package/Ring/AlgEtQ.spec
   contains all the .m files from
    ~/AlgEt/spec
-) Commit/push my fork of the magma repo.
-) Make a pull request to the original repo.
-) Send by email an explanation, with new doc file (if needed) and updated slow tests.

