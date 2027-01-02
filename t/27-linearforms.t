#!/usr/bin/env perl
use strict;
use warnings;

use Config;
my $have_threads;
BEGIN { $have_threads = $Config{useithreads} && eval { require threads; 1 }; }
use Test::More;
use Math::Prime::Util::GMP qw/sieve_linear_forms sieve_linear_forms_next
                              is_prob_prime addint subint muladdint powint divint/;

sub S { [ map { "$_" } &sieve_linear_forms(@_) ] }

# Reference: test every m.
sub brute {
  my($lo, $hi, $forms) = @_;
  my @sol;
  for my $i (0 .. subint($hi,$lo)) {
    my $m = addint($lo,$i);
    push @sol, "$m" unless grep {
      my $v = muladdint("$_->[0]", "$m", "$_->[1]");
      $v =~ /^-/ || !is_prob_prime("$v")
    } @$forms;
  }
  \@sol;
}
sub cmp_brute {
  my($lo, $hi, $forms, $name) = @_;
  is_deeply( S($lo,$hi,$forms), brute($lo,$hi,$forms), $name );
}
sub f {
  my($n, $mult, $alpha) = @_;
  "" . sieve_linear_forms_next(0, [ map { [$mult*$_, $alpha] } 1 .. $n ]);
}

is_deeply( S(1,100,[[1,1],[2,1]]), [1,2,6,18,30,36,78,96], "m+1, 2m+1" );
is_deeply( S(1,1000,[[3,1],[1,1],[2,1]]), [2,6,36,210,270,306,330,336,600,726], "3 forms" );
is_deeply( S(9538620,9993270,[map {[$_,1]} 1..5]),
           [9538620,9780870,9783060,9993270], "endpoints are included" );
is_deeply( [map { f($_,1,1)  } 1..8], [1,1,2,330,10830,25410,512820,512820], "A088250" );
is_deeply( [map { f($_,9,1)  } 1..8], [2,2,4,170,9860,23450,56980,56980], "A372238" );
is_deeply( [map { f($_,1,-1) } 1..8], [3,3,4,6,6,154770,2894220,2894220], "A088651" );
is( f(10,1,1), '434491727670', "A088250(10)" );

is_deeply( S(1,1000,[[1,1],[2,1],[3,1]],3), [2,6,36], "limit" );
is_deeply( S(1,1000,[[1,1]],0), [], "limit 0" );
is_deeply( S(1,"1".("0"x40),[[1,1],[2,1]],4), [1,2,6,18], "limit with a huge range" );
is_deeply( S(1,20,[[1,1]],undef), [1,2,4,6,10,12,16,18], "undef limit" );
is( scalar sieve_linear_forms(1,1000,[map {[$_,1]} 1..3]), 10, "scalar context" );

is_deeply( S(10,5,[[1,1]]), [], "empty when lo > hi" );
is_deeply( S(1,100,[[1,0],[1,1]]), [2], "form value equal to a sieving prime" );
is_deeply( S(1,100,[[1,0],[1,2],[1,-2]]), [5], "inadmissible with one solution" );
is_deeply( S(1,100,[[1,1],[1,1],[2,1]]), S(1,100,[[1,1],[2,1]]), "duplicate forms" );
is_deeply( S(600,603,[[0,2]]), [600..603], "constant prime" );
is_deeply( S(600,603,[[0,4]]), [], "constant composite" );
is_deeply( S(-5,5,[[2,4],[1,2]]), [], "gcd(a,b) > 1, no solution" );
is_deeply( S(-5,5,[[2,4],[1,3]]), [-1], "gcd(a,b) > 1, one solution" );
is_deeply( S(-20,20,[[-1,0]]), [-19,-17,-13,-11,-7,-5,-3,-2], "negative a" );

cmp_brute(1, 20000, [[1,0],[2,1],[4,3]], "Cunningham chains");
cmp_brute(-300, -1, [[-1,0],[-2,-1]], "negative interval");
cmp_brute(-50, 50, [[-3,7],[2,-1],[5,4]], "mixed signs");

{
  my $p = subint(powint(2,521),1);
  is_deeply( S(-1,1,[[0,$p],[$p,$p]]), [0], "large prime constant and fixed candidate" );
  my $c = "340282366920938463463374607431768211457";   # 2^128+1
  cmp_brute(1, 2000, [[6,$c],[12,$c]], "coefficients above 2^128");
  my $A = powint(10,30);
  cmp_brute($A, addint($A,3000), [[1,1],[1,3]], "m above 2^64");
  cmp_brute($A, addint($A,3000), [[1,1],[2,1],[6,1],[8,1]], "m above 2^64, 4 forms");
  cmp_brute("-1000000000000000000500", "-1000000000000000000000",
            [[-1,0],[-1,2]], "large negative bounds");
  my $forms = [[1,0], map { [1, 9699690*$_] } 1..20];
  cmp_brute("10000000000000000000000", "10000000000000000002000", $forms, "21 forms");
}

# Candidates are tested in fixed-width arithmetic while the form values fit a
# machine word, and with mpz after that, so a window can change over.
{
  my($w32, $w63, $w64) = (powint(2,32), powint(2,63), powint(2,64));
  cmp_brute(subint($w32,300), addint($w32,300), [[1,1],[2,1]], "values across 2^32");
  cmp_brute(subint($w63,250), addint($w63,250), [[1,0],[1,2]], "values across 2^63");
  cmp_brute(subint($w64,400), addint($w64,400), [[1,1],[1,3]], "values across 2^64");
  my $m = divint($w64,3);
  cmp_brute(subint($m,300), addint($m,300), [[3,1],[6,1]], "3m+1 across 2^64");
  cmp_brute(subint($w64,300), addint($w64,300), [[1,0],[-1,addint($w64,$w64)]],
            "a decreasing form across 2^64");
}

# Repeated searches, with and without cached state.
{
  my $F = [[1,1],[2,1],[6,1]];
  my $first = S(1, 20000, $F);
  is_deeply( S(1,20000,$F), $first, "same forms again" );
  is_deeply( S(20001,40000,$F), brute(20001,40000,$F), "the next range, same forms" );
  is_deeply( S(1,20000,[[1,1],[2,1]]), brute(1,20000,[[1,1],[2,1]]), "different forms" );
  is_deeply( S(1,20000,$F,5), [@$first[0..4]], "limited, after other forms" );
  Math::Prime::Util::GMP::_GMP_memfree();
  is_deeply( S(1,20000,$F), $first, "after the kept state is released" );
}

SKIP: {
  skip "Perl threads unavailable", 3 unless $have_threads;
  # Exercise the same forms in both interpreters.  A debugging Perl rejects
  # freeing either interpreter's allocations in the other.
  Math::Prime::Util::GMP::_GMP_memfree();
  is( scalar sieve_linear_forms(1,1000000,[[1,0]]), 78498, "warm the parent sieve" );
  my $worker = threads->create(sub {
    my $count = sieve_linear_forms(1,1000000,[[1,0]]);
    Math::Prime::Util::GMP::_GMP_memfree();
    return $count;
  });
  is( $worker->join, 78498, "sieve and small prime table in a child thread" );
  is( scalar sieve_linear_forms(1,100000,[[1,0]]), 9592, "parent search after child cleanup" );
  Math::Prime::Util::GMP::_GMP_memfree();
}

is( sieve_linear_forms_next(3,[[1,0],[1,2],[1,4]]), undef, "inadmissible: none" );
is( sieve_linear_forms_next(2,[[1,0],[1,2],[1,4]]), 3, "inadmissible: the last one" );
is( sieve_linear_forms_next(0,[[1,0],[-1,0]]), undef, "opposing signs: none" );
is( sieve_linear_forms_next(0,[[1009,1009]]), undef, "past the only possible solution" );
is( sieve_linear_forms_next(-1,[[1001,1001]]), undef, "composite gcd: none" );
is( sieve_linear_forms_next(-1000,[[1,0]]), 2, "negative start" );
is( sieve_linear_forms_next(0,[[0,7]]), 1, "only a prime constant" );

ok( !eval { sieve_linear_forms(1,10,[]); 1 }, "empty form list croaks" );
ok( !eval { sieve_linear_forms(1,10,[[1]]); 1 }, "malformed form croaks" );
ok( !eval { sieve_linear_forms(1,10,5); 1 }, "non-arrayref croaks" );
ok( !eval { sieve_linear_forms(1,10,[[1,"x"]]); 1 }, "non-integer croaks" );
ok( !eval { sieve_linear_forms(1,10,[[1,0]],-1); 1 }, "negative limit croaks" );

{
  package Local::FormArg;
  sub TIESCALAR { my $class = shift; bless [@_], $class }
  sub FETCH { die "extra FETCH" unless @{$_[0]}; shift @{$_[0]} }
}
{
  tie my $limit, 'Local::FormArg', 2, undef;
  is_deeply( [sieve_linear_forms(1,11,[[1,0]],$limit)], [2,3], "tied limit" );
  is_deeply( [sieve_linear_forms(1,11,[[1,0]],$limit)], [2,3,5,7,11], "tied undef limit" );
  tie my $bound, 'Local::FormArg', 3, 11, 7, undef;
  is_deeply( [sieve_linear_forms($bound,$bound,[[1,0]])], [3,5,7,11],
             "each tied bound fetched once, even when aliased" );
  is( sieve_linear_forms_next($bound,[[1,0]]), 11, "tied starting point" );
  eval { sieve_linear_forms_next($bound,[[1,0]]) };
  like( $@, qr/n must be defined/, "tied undef starting point" );
  my $pair = [];
  tie $pair->[0], 'Local::FormArg', 1;
  tie $pair->[1], 'Local::FormArg', 2;
  is_deeply( [sieve_linear_forms(1,6,[$pair])], [1,3,5], "tied coefficients" );
}

done_testing();
