##########################################################################
# The RADtool software is a plugin for VMD, which is designed for 
# the analysis of ribosome structures.
#   Copyright (C) 2021  Paul C. Whitford
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#   along with this program.  If not, see <https://www.gnu.org/licenses/>.
##########################################################################

# For questions, contact Paul Whitford (p.whitford@northeastern.edu)


namespace eval RTTESTS {
 ################# Testing routines #################
 
 proc RT-tests {{mode ""} {only {}}} {
  set thresh 0.001
  set trajthresh 0.02
  set SCRIPTPATH $::RADTOOL::radenv(ROTATIONPATH)
  set PDBDIR "$SCRIPTPATH/../share/testfiles"
  set allnames [test_names $PDBDIR]
  if { $mode eq "list" } {
   print_test_list $PDBDIR
   return
  } elseif { $mode eq "select" } {
   # run only the tests named in $only (names as given by "RADtool -test list")
   set sel {}
   foreach n $only {
    if {[regexp {^(full|skip|segment)$} $n]} { set n "traj.$n" }
    if {$n ni $allnames} {
     puts stderr "\"$n\" is not the name of a test. Available tests:"
     print_test_list $PDBDIR
     return
    }
    lappend sel $n
   }
   set only $sel
   puts stderr "Will run the selected test(s): $only"
  } elseif { $mode eq "all" } {
   puts stderr "Will run all tests, including trajectories (may be slow)."
  } elseif {  $mode eq "trajonly" } {
   puts stderr "Will run only the trajectory tests (may be slow)."
  } elseif {  $mode eq "" } {
   puts stderr "Will run tests for single structures (not testing trajectories)."
  } else {
   puts stderr "\"$mode\" is not a supported option with RADtool -test. May run without an option, or with \"all\" or \"trajonly\". These options are only necessary if you plan to analyze trajectories."
   return 
  } 
  # which tests will run
  set torun {}
  foreach n $allnames {
   if { $mode eq "select" } {
    if {$n in $only} { lappend torun $n }
   } elseif { [string match traj.* $n] } {
    if { $mode eq "all" || $mode eq "trajonly" } { lappend torun $n }
   } elseif { $mode ne "trajonly" } {
    lappend torun $n
   }
  }
  set runsingle [expr {[llength [lsearch -all -inline -not -glob $torun traj.*]] > 0}]
  set runtraj [expr {[llength [lsearch -all -inline -glob $torun traj.*]] > 0}]
  set tstart [clock seconds]
  set origDir [pwd]
  set tdir [::RADTOOL::tmppath testingdir]
  if {$tdir eq "testingdir"} {
   # no system temporary folder: use the RADtool folder, as before
   set tdir "$SCRIPTPATH/../testingdir"
  }
  set ::RADTOOL::radenv(ROTTEST) 1
  set passed {} 
  set failed {}
  set numtests 0

  if { ! [file exists $tdir]} {
   file mkdir $tdir
  } 
  cd $tdir
 
  # count the tests (for the progress messages) and estimate the run time
  set ntotal 0
  # duplicated names (e.g. stamp-head) are counted each time they appear
  foreach n $allnames { if {$n in $torun} { incr ntotal } }
  puts stderr "Running $ntotal test(s). [time_estimate $torun]\n"
  ::RADTOOL::progress_context "Running $ntotal tests"

  if { $runsingle } {
   set tests [open "$PDBDIR/testlist" r ]
   set data [read $tests]
   close $tests
   set testlist [split $data \n]
   foreach {test} $testlist {
    regsub -all {^\s+}  $test {} test
    regsub -all {\s+$}  $test {} test
    regsub -all {\s+\|}  $test {|} test
    regsub -all {\|\s+}  $test {|} test
    regsub -all {\s+}  $test { } test
 
    set thistest [split $test "\|"]
 
    if { [llength $thistest] == 0} {
     continue
    }
 
    set name [lindex $thistest 0]
    if { $name ni $torun } {
     continue
    }
 
    if { [llength $thistest] > 6 } {
     puts stderr "Error: testlist file has line with too many entries: $thistest"
     cd $origDir
     return
    }
 
 
    set matchhead [regexp {(-head$)} $name]
    set matchlsu [regexp {^lsu-} $name]
 
    if { $matchlsu == 1 } {
     # LSU only: name|file|LSU chain|expected values (STAMP-aligned residues,
     # residues used for the fit, RMSD, fit rotation by rows, fit translation)
     incr numtests
     ::RADTOOL::progress_context "Test $numtests of $ntotal: $name"
     if { [llength $thistest] != 4 } {
      puts "warning: testlist file has wrong number of entries: $thistest"
      puts "skipping test"
      continue
     }
     set l [lindex $thistest 1]
     set lc [lindex $thistest 2]
     set vals [lindex $thistest 3]
     set t0 [clock milliseconds]
     puts "Starting test: $name"
     if { $name eq "lsu-stamp" } {
      set values [callRAD -precision 2 -stamp -LSUonly -l $PDBDIR/$l -lc $lc -o $tdir/ribrottesting.tmpfile -overwrite]
     } elseif { $name eq "lsu-stamp-outin" } {
      set values [callRAD -precision 2 -stamp -LSUonly -l $PDBDIR/$l -lc $lc -o $tdir/ribrottesting.tmpfile -align_out $tdir/tmp.ao -cores_out $tdir/tmp.co -overwrite]
      set values [callRAD -precision 2 -LSUonly -l $PDBDIR/$l -lc $lc -o $tdir/ribrottesting.tmpfile -align_in $tdir/tmp.ao -cores_in $tdir/tmp.co -overwrite]
      removetmpfiles $tdir
     } elseif { $name eq "lsu-stamp-noprune" } {
      set values [callRAD -precision 2 -stamp -LSUonly -noprune -notall -l $PDBDIR/$l -lc $lc -o $tdir/ribrottesting.tmpfile -overwrite]
     } else {
      puts "ERROR: name $name not recognized"
      cd $origDir
      return
     }
     lassign [compareline $vals $values $thresh] pass difflist
     if {$pass == 1} {
      puts "Passed test: $name ([elapsed $t0])\n"
      lappend passed $name
     } else {
      puts stderr "Failed test: $name ([elapsed $t0])\nexpected:\n$vals\nobtained:\n$values"
      if { $values ne {} } {
       puts stderr "The following elements differed from the benchmark by more than the allowable threshold ($thresh for quantities smaller than 50, or [expr $thresh*10] otherwise):\n [join $difflist]\n\n"
      }
      lappend failed $name
     }
     removertmpfile $tdir
    } elseif { $matchhead == 0 } {
     incr numtests
     ::RADTOOL::progress_context "Test $numtests of $ntotal: $name"
     if { [llength $thistest] < 6 && $name ne "bundle" && $name ne "bundlecif" } {
      puts "warning: testlist file has line with too few entries: $thistest"
      puts "skipping test"
      continue
     }
     if { $name eq "bundle" || $name eq "bundlecif"  } {
      set structures [lindex $thistest 1]
      set filelist {}
      foreach {test} $structures {
       lappend filelist "$PDBDIR/$test " 
      }
      set filelist [join $filelist]
      set vals [lindex $thistest 2]
     } else {
      set l [lindex $thistest 1]
      set s [lindex $thistest 2]
      set lc [lindex $thistest 3]
      set sc [lindex $thistest 4]
      set vals [lindex $thistest 5]
     } 
     set t0 [clock milliseconds]
     puts "Starting test: $name"
     if { $name eq "basic" } {
      set values [callRAD -precision 2 -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -noprune -notall -overwrite]
     } elseif { $name eq "bundle" || $name eq "bundlecif" } {
      set values [callRAD  -precision 2 -stamp -bundle $filelist -o $tdir/ribrottesting.tmpfile -overwrite]
     } elseif { $name eq "alignin" } {
      set values [callRAD  -precision 2 -align_in $PDBDIR/$l.align -noprune -notall  -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite]
     } elseif { $name eq "stamp" || $name eq "stamp-single" } {
      set values [callRAD  -precision 2 -nofindhead -stamp -noprune -notall -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite -align_out $tdir/ao.out -cores_out $tdir/co.out]
      catch {file delete -force $tdir/ao.out} tv
      catch {file delete -force $tdir/co.out } tv
     } elseif { $name eq "findhead"} {
      set values [callRAD  -precision 2 -stamp -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite -align_out $tdir/ao.out -cores_out $tdir/co.out]
      catch {file delete -force $tdir/ao.out} tv 
      catch {file delete -force $tdir/co.out} tv 
     } elseif { $name eq "findhead-outin"} {
      set values [callRAD  -precision 2 -stamp -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -cores_out $tdir/tmp.co -align_out $tdir/tmp.ao -overwrite]
      set values [callRAD  -precision 2 -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -cores_in $tdir/tmp.co -align_in $tdir/tmp.ao -overwrite]
      removetmpfiles $tdir
     } elseif { $name eq "findhead-outin-sub"} {
      # this test will perform alignment for the LSU-SSU assembly, but then repeat only the SSU analysis using the alignment and cores files from the full assembly.
      set values [callRAD  -precision 2 -stamp -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -cores_out $tdir/tmp.co -align_out $tdir/tmp.ao -overwrite]
      set values [callRAD  -precision 2 -s $PDBDIR/$s -SsUonly -sc $sc -o $tdir/ribrottesting.tmpfile -cores_in $tdir/tmp.co -align_in $tdir/tmp.ao -overwrite]
      removetmpfiles $tdir
 
     } elseif { $name eq "alignin-prune" } {
      set values [callRAD  -precision 2 -align_in $PDBDIR/$l.align -pruneby 1 -notall -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite]
     } elseif { $name eq "alignin-prune-all"} {
      set values [callRAD  -precision 2 -align_in $PDBDIR/$l.align -pruneby 1 -l $PDBDIR/$l -s $PDBDIR/$s -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite]
     } else {
      puts "ERROR: name $name not recognized"
      cd $origDir
      return
     }
 
     lassign [compareline $vals $values $thresh] pass difflist
 
     if {$pass == 1} {
      puts "Passed test: $name ([elapsed $t0])\n"
      lappend passed $name
     } else {
      puts stderr "Failed test: $name ([elapsed $t0])\nexpected:\n$vals\nobtained:\n$values"
      if { $values ne {} } {
       puts stderr "The following elements differed from the benchmark by more than the allowable threshold ($thresh for quantities smaller than 50, or [expr $thresh*10] otherwise):\n $difflist\n\n"
      }
      lappend failed $name
     }
     removertmpfile $tdir
 
    } elseif { $matchhead == 1 } {
     incr numtests
     ::RADTOOL::progress_context "Test $numtests of $ntotal: $name"
     if { [llength $thistest] != 4 } {
      puts "warning: testlist file has wrong number of entries: $thistest"
      puts "skipping test"
      continue
     }
     set s [lindex $thistest 1]
     set sc [lindex $thistest 2]
     set vals [lindex $thistest 3]
     set t0 [clock milliseconds]
     puts "Starting test: $name"
 
     if { $name eq "basic-head" } {
      set values [callRAD  -precision 2 -SSUonly -s $PDBDIR/$s  -sc $sc -o $tdir/ribrottesting.tmpfile -noprune -notall -overwrite]
     } elseif { $name eq "alignin-head" } {
      set values [callRAD  -precision 2 -SSUonly -align_in $PDBDIR/$s.align -noprune -notall  -s $PDBDIR/$s -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite]
     } elseif { $name eq "stamp-head" } {
      set values [callRAD  -precision 2 -nofindhead -stamp  -s $PDBDIR/$s -SSUonly -noprune -notall -sc $sc -o $tdir/ribrottesting.tmpfile -cores_out $tdir/co.out -align_out $tdir/ao.out -overwrite]
     catch {file delete -force $tdir/ao.out} tv 
     catch {file delete -force $tdir/co.out} tv 
     } elseif { $name eq "findhead-outin-head"} {
      set values [callRAD  -precision 2 -stamp -s $PDBDIR/$s -ssuonly -sc $sc -o $tdir/ribrottesting.tmpfile -cores_out $tdir/tmp.co -align_out $tdir/tmp.ao -overwrite]
      set values [callRAD  -precision 2 -s $PDBDIR/$s -SsUonly -sc $sc -o $tdir/ribrottesting.tmpfile -cores_in $tdir/tmp.co -align_in $tdir/tmp.ao -overwrite]
      removetmpfiles $tdir
     } elseif { $name eq "stamp-outin-head" } {
      set values [callRAD  -precision 2 -nofindhead -stamp  -s $PDBDIR/$s -SSUonly -noprune -notall -sc $sc -o $tdir/ribrottesting.tmpfile -align_out $tdir/tmp.ao -cores_out $tdir/tmp.co -overwrite]
      set values [callRAD  -precision 2 -s $PDBDIR/$s -SSUonly -noprune -notall -sc $sc -o $tdir/ribrottesting.tmpfile -align_in $tdir/tmp.ao -cores_in $tdir/tmp.co -overwrite]
      removetmpfiles $tdir
     } elseif { $name eq "alignin-prune-head" } {
      set values [callRAD  -precision 2 -align_in $PDBDIR/$s.align -pruneby 1 -SSUonly -notall -s $PDBDIR/$s -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite]
     } elseif { $name eq "alignin-prune-all-head"} {
      set values [callRAD  -precision 2 -align_in $PDBDIR/$s.align -pruneby 1 -SSUonly -s $PDBDIR/$s -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite]
     } else {
      puts "ERROR: name $name not recognized"
      cd $origDir
      return
     }
 
     lassign [compareline $vals $values $thresh] pass difflist
 
     if {$pass == 1} {
      puts "Passed test: $name ([elapsed $t0])\n"
      lappend passed $name
     } else {
      puts stderr "Failed test: $name ([elapsed $t0])\nexpected:\n$vals\nobtained:\n$values"
      puts stderr "The following elements differed from the benchmark by more than the allowable threshold ($thresh for quantities smaller than 50, or [expr $thresh*10] otherwise):\n [join $difflist]\n\n"
      lappend failed $name
     }
     removertmpfile $tdir
    } 
    mol delete all
   }
  }
  if { $runtraj } {
   set ::RADTOOL::radenv(ROTTESTTRAJ) 1
   # format of the file is to list the method on a line, followed by the PDB and traj files
   # next line, the flags and number of frames (N, values given, below)
   # next N lines give the values for each frame
   # stamp|6gz4-pdb-bundle1.pdb|6gz4-pdb-bundle2.pdb|G|A|-1.56 3.60 -19.61 19.42 5.20 -55.24 
   set tests [open "$PDBDIR/testlist.traj" r ]
   set data [read $tests]
   close $tests
   set testinfo [split $data \n]
   set nlines [ llength $testinfo ] 
   set trajnum 0
   for {set i 0} {$i < $nlines-1} {incr i} {
    incr trajnum
    set type [lindex $testinfo $i]
    set name "traj.$type"
    set selected [expr {$name in $torun}]
    if { $selected } {
     incr numtests
     ::RADTOOL::progress_context "Test $numtests of $ntotal: trajectory ($type)"
     puts "testing trajectory $type"
     set t0 [clock milliseconds]
    }
    incr i
    if { $type eq "skip" } {
     set skip [lindex $testinfo $i]
     incr i
    } elseif { $type eq "segment" } {
     set segment [lindex $testinfo $i]
     incr i
    }
    set files [lindex $testinfo $i]
    set pdb [lindex [split $files "\ "] 0]
    set filelist ""
    for {set j 0} {$j < [llength $files]} {incr j} {
     set filelist "$filelist $PDBDIR/[lindex $files $j]"
    }
    incr i
    set chains [ lindex $testinfo $i ]
    set sc [lindex [split $chains "\ "] 0]
    set lc [lindex [split $chains "\ "] 1]
    if { ! $selected } {
     # skip the line with the reference values
     incr i
     continue
    }
    if { $type eq "full" } {
     set values [callRAD  -precision 2 -align_in $PDBDIR/$pdb.align  -traj $filelist -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite -ot $tdir/ribrottesting.traj.out.tmpfile]
    } elseif { $type eq "skip" }  {
     set values [callRAD  -precision 2  -align_in $PDBDIR/$pdb.align -t_step $skip -traj $filelist -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite -ot $tdir/ribrottesting.traj.out.tmpfile]
    } elseif { $type eq "segment" }  {
     set values [callRAD  -precision 2  -align_in $PDBDIR/$pdb.align -t_seglength $segment -traj $filelist -lc $lc -sc $sc -o $tdir/ribrottesting.tmpfile -overwrite -ot $tdir/ribrottesting.traj.out.tmpfile]
    } else {
     puts stderr "Error:  $traj option \"$type\" not supported for testing\nExiting without completing.\n"
     cd $origDir
     return
    }
 
    incr i
    set refvals [lindex $testinfo $i]
 
    set fileh [open "$tdir/ribrottesting.traj.out.tmpfile" r ]
    set trajvals [read $fileh]
    close $fileh
 
    set fileh [open "$PDBDIR/$refvals" r ]
    set targetvals [read $fileh]
    close $fileh
 
    set passthis 0
 
    if { $targetvals eq $trajvals } {
     #output is identical
     set passthis 1
    } else {
     # output is not identical
     set datatraj [split $trajvals "\n"]
     set datatarget [split $targetvals "\n"]
     if { [llength $datatraj] == [llength $datatarget] } {
      # will check line-by-line, if they are the same length
      set sameline 0
      for {set j 1 } { $j < [llength $datatraj] } {incr j} {
       # skipping first line, since it is supposed to be a comment
       set trajline [join [lindex $datatraj $j]]
       set targetline [join [lindex $datatarget $j]]
       lassign [compareline $targetline $trajline $trajthresh] pass difflist
       if { $pass == 1 } {
        incr sameline
       } else {
        puts stderr "Difference in frame # $j, entry/entries # [join $difflist]"
       }
      }
      if { [expr $sameline + 1] == [llength $datatraj] } {
       set passthis 1
      }
     } 
    }
 
    if {$passthis == 1} {
     puts "Passed test: $name ([elapsed $t0])"
     lappend passed $name
    } else {
     puts stderr "Failed test: $name ([elapsed $t0])
 expected:\n$targetvals
 calculated:\n$trajvals
 Note: Numerical/rounding differences that are platform-dependent may lead to
 occasional test failures.  If you are interested in using this tool for the 
 analysis of simulations, and some tests are failed, you should decide if the 
 differences between expected and calculated values are significant. For example, 
 a single quantity being off by 0.01 is likely nothing to be concerned about. 
 But, if an angle were to differ by 0.5, there is likely a problem with the tool."
     lappend failed $name
    }
    removertmpfile $tdir
    removerttmpfile $tdir
    mol delete all
   }
   unset ::RADTOOL::radenv(ROTTESTTRAJ)
  }
 
  set ttot [expr {[clock seconds] - $tstart}]
  puts stderr "\nTotal time for the tests: [format_time $ttot]"
  if { [llength $passed] == $numtests } {
   if { $mode eq "select" } {
    puts stderr "\n\nRADTOOL-TEST PASSED ALL SELECTED TESTS ($numtests)!\n\n"
   } elseif { $mode eq "all" } {
    puts stderr "\n\nRADTOOL-TEST PASSED ALL TESTS!\n\n"
   } elseif { $mode eq "trajonly" } {
    puts stderr "\n\nRADTOOL-TEST PASSED ALL TRAJECTORY TESTS!\n\n"
   } else {
    puts stderr "\n\nRADTOOL-TEST PASSED ALL (non-trajectory-based) TESTS!\n\n"
   }
  } else {
 
   puts stderr "RADTOOL-TEST Summary: Passed [llength $passed] tests and failed [llength $failed] tests."
  
   if { [llength $passed] > 0 } {
    puts stderr "	Passed tests: $passed"
   }
   if { [llength $failed] > 0 } {
    puts stderr "	Failed tests: $failed"
   }
  }
  unset ::RADTOOL::radenv(ROTTEST)
  cd $origDir
 }
 
 # Names of all tests, in the order they run (single-structure tests from
 # testlist, then trajectory tests from testlist.traj, named traj.<type>).
 proc test_names {PDBDIR} {
  set names {}
  set f [open "$PDBDIR/testlist" r]
  foreach l [split [read $f] \n] {
   if {[string first "|" $l] >= 0} {
    lappend names [string trim [lindex [split $l "|"] 0]]
   }
  }
  close $f
  set f [open "$PDBDIR/testlist.traj" r]
  foreach l [split [read $f] \n] {
   set l [string trim $l]
   if {$l in {full skip segment}} { lappend names "traj.$l" }
  }
  close $f
  return $names
 }

 proc print_test_list {PDBDIR} {
  puts stderr "\nAvailable tests (run one or more with: RADtool -test <name> \[<name> ...\]):"
  set seen {}
  foreach n [test_names $PDBDIR] {
   if {$n in $seen} { continue }
   lappend seen $n
   puts stderr [format "   %-24s %s" $n [test_description $n]]
  }
  puts stderr ""
 }

 proc test_description {n} {
  switch -glob -- $n {
   traj.full    { return "trajectory, all frames (approx. [format_time [test_seconds $n]])" }
   traj.skip    { return "trajectory, every Nth frame (approx. [format_time [test_seconds $n]])" }
   traj.segment { return "trajectory, read in segments (approx. [format_time [test_seconds $n]])" }
   bundle*      { return "multi-file bundle (approx. [format_time [test_seconds $n]])" }
   *-head       { return "isolated SSU (approx. [format_time [test_seconds $n]])" }
   lsu-*        { return "isolated LSU (approx. [format_time [test_seconds $n]])" }
   default      { return "LSU + SSU (approx. [format_time [test_seconds $n]])" }
  }
 }

 # Approximate run time (s) of each test, measured on a typical Linux
 # workstation (one core, VMD 1.9.4).  Only used for the time estimate.
 variable testSeconds
 array set testSeconds {
  basic 2 basic-head 1 stamp-head 7 findhead-outin-head 4 alignin-head 1
  alignin-prune-head 1 alignin-prune-all-head 2 stamp-outin-head 8
  alignin 2 alignin-prune 2 alignin-prune-all 3 stamp 40 stamp-single 14
  findhead 25 findhead-outin 25 findhead-outin-sub 25 bundle 11 bundlecif 32
  lsu-stamp 5 lsu-stamp-outin 6 lsu-stamp-noprune 10
  traj.full 3 traj.skip 3 traj.segment 3
 }
 proc test_seconds {n} {
  variable testSeconds
  if {[info exists testSeconds($n)]} { return $testSeconds($n) }
  return 10
 }

 proc time_estimate {torun} {
  set tot 0
  foreach n $torun { incr tot [test_seconds $n] }
  return "This usually takes about [format_time $tot] (it may take longer on a slower computer)."
 }

 proc format_time {sec} {
  if {$sec < 60} { return "$sec s" }
  set m [expr {$sec / 60}]
  set r [expr {$sec % 60}]
  if {$m >= 2 && $r >= 30} { incr m }
  if {$m >= 2} { return "$m min" }
  return "$m min $r s"
 }

 proc elapsed {t0} {
  return [format "%.1f s" [expr {([clock milliseconds] - $t0) / 1000.0}]]
 }

 ##############END OF TESTING ROUTINES###############
 
 proc compareline {vals values thresh} {
  set pass 0
  set expected [join $vals]
  set obtained [join $values]
  set difflist {}
  if { [llength $expected] == [llength $obtained] } {
   set same 0
   for {set i 0} {$i < [llength $expected]} {incr i} {
    set v1 [lindex $expected $i]
    set v2 [lindex $obtained $i]
    if {$v1 == $v2} {
     incr same
    } elseif {[expr sqrt((($v1-$v2))**2) ] < $thresh } {
     # if not identical, make sure they are close enough
     incr same
    } elseif {[expr sqrt((($v1-$v2))**2) ] < [expr 10*$thresh] && [expr sqrt($v1**2)] > 50.0 } {
     # since it is a larger quantity, we can relax the precision of the comparison
     incr same
    } else {
     lappend difflist "\n\t[expr $i+1] ($v1 vs. $v2)"
    }
   }
   if {$same == [llength $expected]} {
    set pass 1
   }
  }
  return [list $pass $difflist]
 }
 
 proc callRAD {args} {
  set values {}
  if {[catch {
   set values [::RADTOOL::RADtool $args]
  } errorMessage] != 0} {
   puts stderr "RADtool exited with the following error:\n$errorMessage"
  }
  return $values
 }
 
 proc removetmpfiles {dir} {
   if {[catch {
    file delete -force $dir/tmp.ao 
    file delete -force $dir/tmp.co 
   } errorMessage] != 0} {
    puts stderr "unable to remove tmp files.\n$errorMessage"
   }
 }
 
 proc removertmpfile {dir} {
   if {[catch {
    file delete -force $dir/ribrottesting.tmpfile
   } errorMessage] != 0} {
    puts stderr "unable to remove tmp file.\n$errorMessage"
   }
 } 
 
 proc removerttmpfile {dir} {
   if {[catch {
    file delete -force $dir/ribrottesting.traj.out.tmpfile 
   } errorMessage] != 0} {
    puts stderr "unable to remove tmp file.\n$errorMessage"
   }
 } 

}  
