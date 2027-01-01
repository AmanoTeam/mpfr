/* tyn -- test file for the Bessel function of second kind

Copyright 2007-2027 Free Software Foundation, Inc.
Contributed by the Pascaline and Caramba projects, INRIA.

This file is part of the GNU MPFR Library.

The GNU MPFR Library is free software; you can redistribute it and/or modify
it under the terms of the GNU Lesser General Public License as published by
the Free Software Foundation; either version 3 of the License, or (at your
option) any later version.

The GNU MPFR Library is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public
License for more details.

You should have received a copy of the GNU Lesser General Public License
along with the GNU MPFR Library; see the file COPYING.LESSER.
If not, see <https://www.gnu.org/licenses/>. */

#include "mpfr-test.h"

/* cf https://sympa.inria.fr/sympa/arc/mpfr/2026-04/msg00030.html.
   Here we also check with yn, since the asymptotic code is shared
   between jn and yn. */
static void
bug20260429 (void)
{
  mpfr_t x, y;

  mpfr_inits2 (53, x, y, (mpfr_ptr) 0);
  mpfr_set_str (x, "0x1.cb4be019405f6p+76", 0, MPFR_RNDN);
  mpfr_set_str (y, "0x1.1da5d1658ff1bp-39", 0, MPFR_RNDN);
  mpfr_yn (x, -4, x, MPFR_RNDN);
  /* Result checked with Pari/GP */
  if (! mpfr_equal_p (x, y))
    {
      printf ("Error in bug20260429\n");
      printf ("expected ");
      mpfr_dump (y);
      printf ("got      ");
      mpfr_dump (x);
      exit (1);
    }
  mpfr_clears (x, y, (mpfr_ptr) 0);
}

/* this bug was found and patched by Laurent Thery using AI. For a complete
   description of the bug, see the same test case in tjn.c */
static void
bug20261206 (void)
{
  mpfr_t res, expected, z;
  mpfr_prec_t prec = 128;
  int i;
  static const struct {
    long order;
    int e;                 /* z = 2^e */
    const char *expected;  /* rounded to nearest on 128 bits */
  } t[] = {
      { 1073741823, 60,
        "-0x1.39cbb5dfd25197baeb86aa11eb588294p-31" }
    , { 1073741824, 60,
        "-0x1.0591a2dac63244801f91165b7e5543b6p-31" }
    , { -1073741823, 60,
        "0x1.39cbb5dfd25197baeb86aa11eb588294p-31" }
    , { -1073741824, 60,
        "-0x1.0591a2dac63244801f91165b7e5543b6p-31" }
    , { 2147483647, 62,
        "-0x1.67a818a743f3c8c1fb032c0305ac8f82p-32" }
    , { -2147483647, 62,
        "0x1.67a818a743f3c8c1fb032c0305ac8f82p-32" }
    , { -2147483647 - 1, 62,
        "-0x1.8378350febe617675360d14676c53bcep-33" }
#if LONG_MAX > 2147483647
    , { 4611686018427387903, 124,
        "0x1.904550df4905fcb2303c0ca4f8c0078ap-63" }
    , { 4611686018427387904, 124,
        "-0x1.46aa301c5e70b06c72b352206727340cp-65" }
    , { -4611686018427387903, 124,
        "-0x1.904550df4905fcb2303c0ca4f8c0078ap-63" }
    , { -4611686018427387904, 124,
        "-0x1.46aa301c5e70b06c72b352206727340cp-65" }
    , { 4611686018427387904, 127,
        "-0x1.cc736e281ad834ee97ac4ff822ca0026p-69" }
    , { 4611686018427387905, 127,
        "-0x1.2081a7c00ffd4d6b261fa4baf537523p-64" }
    , { 9223372036854775807, 126,
        "0x1.97fba173efd3d314fcc455a416fad272p-64" }
    , { -9223372036854775807, 126,
        "-0x1.97fba173efd3d314fcc455a416fad272p-64" }
    , { -9223372036854775807 - 1, 126,
        "0x1.4e151504edf738d8356fb95bf9d43fb4p-68" }
#endif
  };

  mpfr_inits2 (prec, res, expected, z, (mpfr_ptr) NULL);

  for (i = 0; i < numberof (t); i++)
    {
      mpfr_set_ui_2exp (z, 1, t[i].e, MPFR_RNDN);
      mpfr_set_str (expected, t[i].expected, 0, MPFR_RNDN);

      mpfr_yn (res, t[i].order, z, MPFR_RNDN);

      if (! mpfr_equal_p (res, expected))
        {
          printf ("Error in bug20261206 for n=%ld, z=2^%d\n",
                  t[i].order, t[i].e);
          printf ("expected ");
          mpfr_dump (expected);
          printf ("got      ");
          mpfr_dump (res);
          exit (1);
        }
    }

  mpfr_clears (res, expected, z, (mpfr_ptr) NULL);
}

int
main (int argc, char *argv[])
{
  mpfr_t x, y;
  long n;
  mpfr_prec_t prec = 53;

  tests_start_mpfr ();

  bug20260429 ();

  /* this bug was found by Laurent Thery using AI */
  bug20261206 ();

  mpfr_init (x);
  mpfr_init (y);

  if (argc != 1)
    {
      if (argc != 4)
        {
          printf ("Usage: tyn n x prec\n");
          exit (1);
        }
      n = atoi (argv[1]);
      prec = atoi (argv[3]);
      mpfr_set_prec (x, prec);
      mpfr_set_prec (y, prec);
      mpfr_set_str (x, argv[2], 10, MPFR_RNDN);
      mpfr_yn (y, n, x, MPFR_RNDN);
      printf ("Y(%ld,", n);
      mpfr_out_str (stdout, 10, 0, x, MPFR_RNDN);
      printf (")=");
      mpfr_out_str (stdout, 10, 0, y, MPFR_RNDN);
      printf ("\n");
      goto end;
    }

  /* special values */
  mpfr_set_nan (x);
  mpfr_yn (y, 17, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_nan_p (y));

  mpfr_set_inf (x, 1); /* +Inf */
  mpfr_yn (y, 17, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_cmp_ui (y, 0) == 0 && MPFR_IS_POS (y));

  mpfr_set_inf (x, -1); /* -Inf */
  mpfr_yn (y, 17, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_nan_p (y));

  mpfr_set_ui (x, 0, MPFR_RNDN); /* +0 */
  mpfr_yn (y, 0, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_NEG (y)); /* y0(+0)=-Inf */
  mpfr_yn (y, 17, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_NEG (y)); /* y17(+0)=-Inf */
  mpfr_yn (y, -17, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_POS (y)); /* y(-17,+0)=+Inf */
  mpfr_yn (y, -42, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_NEG (y)); /* y(-42,+0)=-Inf */

  mpfr_set_ui (x, 0, MPFR_RNDN);
  mpfr_neg (x, x, MPFR_RNDN); /* -0 */
  mpfr_yn (y, 0, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_NEG (y)); /* y0(-0)=-Inf */
  mpfr_yn (y, 17, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_NEG (y)); /* y17(-0)=-Inf */
  mpfr_yn (y, -17, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_POS (y)); /* y(-17,-0)=+Inf */
  mpfr_yn (y, -42, x, MPFR_RNDN);
  MPFR_ASSERTN(mpfr_inf_p (y) && MPFR_IS_NEG (y)); /* y(-42,-0)=-Inf */

  mpfr_set_prec (x, 53);
  mpfr_set_prec (y, 53);

  mpfr_set_ui (x, 1, MPFR_RNDN);
  mpfr_yn (y, 0, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "0.00010110100110000000001000100110111100110101100011011111");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=0, x=1, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

  mpfr_set_ui (x, 1, MPFR_RNDN);
  mpfr_yn (y, 1, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "-0.110001111111110110010000001111101011001101011100101");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=1, x=1, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

  mpfr_set_ui (x, 1, MPFR_RNDN);
  mpfr_yn (y, -1, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "0.110001111111110110010000001111101011001101011100101");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=-1, x=1, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

  mpfr_set_ui (x, 1, MPFR_RNDN);
  mpfr_yn (y, 2, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "-1.101001101001001100100010101001000101101000010010001");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=2, x=1, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

  mpfr_set_ui (x, 1, MPFR_RNDN);
  mpfr_yn (y, -2, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "-1.101001101001001100100010101001000101101000010010001");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=-2, x=1, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

  mpfr_set_ui (x, 1, MPFR_RNDN);
  mpfr_yn (y, 17, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "-0.11000100111000100010101101011000110011001101100001011E60");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=17, x=1, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

  mpfr_set_ui (x, 1, MPFR_RNDN);
  mpfr_yn (y, -17, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "0.11000100111000100010101101011000110011001101100001011E60");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=-17, x=1, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

  mpfr_set_ui (x, 17, MPFR_RNDN);
  mpfr_yn (y, 1, x, MPFR_RNDN);
  mpfr_set_str_binary (x, "0.00101010110011011111001100000001101011011001111111");
  if (mpfr_cmp (x, y))
    {
      printf ("Error in mpfr_yn for n=1, x=17, rnd=MPFR_RNDN\n");
      printf ("Expected "); mpfr_dump (x);
      printf ("Got      "); mpfr_dump (y);
      exit (1);
    }

 end:
  mpfr_clear (x);
  mpfr_clear (y);

  tests_end_mpfr ();
  return 0;
}
