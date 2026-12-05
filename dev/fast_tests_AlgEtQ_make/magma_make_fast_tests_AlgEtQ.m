/////////////////////////////////////////////////////
// MIT License
//
// Copyright (c) 2022–2026 Stefano Marseglia
// stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
// Original code available at https://github.com/stmar89/AlgEt
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
/////////////////////////////////////////////////////

/*
    This script collects all the fast tests from the various .m files in AlgEtQ/ and puts them in a
    file (or files) which can then be run.

    input:
        - input: = a spec file containing a folder and a sequence of .m files to be scanned
        - output_file:= fast_tests_AlgEtQ.txt
        or 
        - prefix: = a prefix for the output files. If assigned, the output files will be named
          prefix_filename.txt
          Each of these files starts with SetQuitOnError(true) and ends by printing the line
          "### All the tests in this file were run", so that a failed or interrupted run can be
          detected.
        - attach_spec: (optional, only with prefix) if assigned, each output file attaches the spec
          file given in input, so that it can be run on its own. Otherwise, the files do not attach
          any spec.
        - also_attach: (optional) a comma separated list of spec files, which are attached before
          the one in input, e.g. ../../spec,../../specMtrx for the tests in specMod.


For example:
    magma -b input:=AlgEtQ.spec prefix:=../../../test/Ring/AlgEtQ/test generate_tests.m
    magma -b input:=../../spec prefix:=split_tests/test attach_spec:=1 magma_make_fast_tests_AlgEtQ.m
    magma -b input:=../../specMod prefix:=split_tests/test_Mod attach_spec:=1 also_attach:=../../spec,../../specMtrx magma_make_fast_tests_AlgEtQ.m
*/


assert assigned input;
assert assigned output_file xor assigned prefix;
if assigned prefix and not assigned no_attach_spec and not assigned attach_spec then
    no_attach_spec := true;
end if;
SetColumns(0);
SetAutoColumns(false);

find_next:=function(inp,pos,str);
    //find the next occurrence in inp of str starting from the character inp[pos]. returns the
    //position of the character right after str.
    // if Eof is reached returns 0;
    assert pos gt 0;
    if pos eq #inp then
        return 0;
    end if;
    while inp[pos] ne str[1] do
        pos+:=1;
        if pos eq #inp then
            return 0;
        end if;
    end while;
    n:=#str-1;
    while not inp[pos..pos+n] eq str do
        if pos+n+1 gt #inp then
            return 0;
        end if;
        pos +:=1;
    end while;
    return pos+n+1;
end function;


count_indentation := function(line)
    return #b where _, b, _ := Regexp("^[  ]*", line);
end function;

// this returns the empty string if no tests were found
generate_test_content_from_file:=function(folder, filename)
    inp := Read(Sprintf("%o/%o", folder, filename));
    pos:=1;
    t0:=find_next(inp,pos,"/* TESTS");
    if t0 eq 0 then // the file has no block of tests
        return "";
    end if;
    t1:=find_next(inp,t0,"*/")-3;
    inp_local:=inp[t0..t1];
    // Remove trailing newlines
    while #inp_local gt 0 and inp_local[#inp_local] eq "\n" do
        Prune(~inp_local);
    end while;
    if StripWhiteSpace(inp_local) eq "" then
        return "";
    end if;
    // We remove the unecessary indentation
    lines := Split(inp_local,"\n" : IncludeEmpty);
    identation := Min([count_indentation(line) : line in lines | line ne ""]);
    lines := [line eq "" select line else line[identation+1..#line] : line in lines | line ne ""];
    inp_local := Join(lines,"\n");
    out := Sprintf("// Tests from %o/%o\n", folder, filename);
    // Reset assertions for each block, since some tests lower them at the end
    out cat:= "SetAssertions(2);\n";
    out cat:= "time_start_local := Cputime();\n";
    out cat:= inp_local;
    out cat:= "\nSprintf(\" time %o\", Cputime(time_start_local));\n";
    return out;
end function;



header := "// This file was generated by package/Ring/AlgEtQ/magma_make_fast_tests_AlgEtQ.m\n";
header cat:= "// Do not edit this file manually!\n";
if not assigned no_attach_spec then
    if assigned also_attach then
        for spec in Split(also_attach,",") do
            header cat:= "AttachSpec(\"" cat spec cat "\");\n";
        end for;
    end if;
    header cat:= "AttachSpec(\"" cat input cat "\");\n";
end if;
// IncludeEmpty keeps the empty string before the leading "/" of an absolute path: without it, the
// folder of "/a/b/spec" was the relative path "a/b", and Read failed unless run from "/".
base_folder := Join(s[1..#s-1], "/") where s := Split(input, "/" : IncludeEmpty);
if base_folder eq "" then
    base_folder := ".";
end if;
input_split := Split(Read(input)," \t\n");//Split by spaces, tabs and newlines
assert input_split[#input_split] eq "}";
if input_split[1][1] eq "{" then // it is a list of files
    folder := base_folder;
    files := input_split[2..#input_split-1];
else
    folder := Join([base_folder, input_split[1]], "/");
    assert input_split[2] eq "{" and input_split[#input_split] eq "}";
    files := input_split[3..#input_split-1];
end if;

tests := [<filename, generate_test_content_from_file(folder, filename)> : filename in files];
// Remove empty tests
tests := [elt : elt in tests | elt[2] ne ""];

if assigned prefix then
    // One standalone file per source file.
    // SetQuitOnError makes Magma exit with a non-zero status at the first runtime error, and the
    // last line is printed only if the whole file was run: both are used to detect failures.
    for elt in tests do
        out := header cat "SetQuitOnError(true);\n" cat elt[2];
        out cat:= "\nprint \"### All the tests in this file were run\";\nquit;";
        Write(Sprintf("%o_%o", prefix, elt[1]), out : Overwrite := true);
    end for;
else
    assert assigned output_file;
    // A single file: header once, then all the tests, then the total time
    out := header cat "time_start := Cputime();\n";
    out cat:= Join([elt[2] : elt in tests], "\n");
    out cat:= "\nSprintf(\"Total time %o\", Cputime(time_start));\nquit;";
    Write(output_file, out : Overwrite := true);
end if;

quit;

