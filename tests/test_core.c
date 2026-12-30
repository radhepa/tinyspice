/*
 * test_core.c - unit tests for the building blocks.
 * Build and run with:  make test
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "analysis.h"
#include "devices.h"
#include "netlist.h"
#include "solver.h"

static int failures = 0, checks = 0;

#define CHECK(cond, ...)                                  \
    do {                                                  \
        checks++;                                         \
        if (!(cond)) {                                    \
            failures++;                                   \
            printf("FAIL %s:%d: ", __FILE__, __LINE__);   \
            printf(__VA_ARGS__);                          \
            printf("\n");                                 \
        }                                                 \
    } while (0)

static int close_to(double a, double b, double rel)
{
    return fabs(a - b) <= rel * fmax(fabs(a), fabs(b)) + 1e-300;
}

static void test_lu_small(void)
{
    /* 2x + y - z = 8, -3x - y + 2z = -11, -2x + y + 2z = -3  ->  x=2, y=3, z=-1 */
    double a[9] = {2, 1, -1, -3, -1, 2, -2, 1, 2};
    double b[3] = {8, -11, -3};
    int piv[3];
    CHECK(lu_factor(a, 3, piv) == 0, "3x3 factor failed");
    lu_solve(a, 3, piv, b);
    CHECK(close_to(b[0], 2, 1e-12) && close_to(b[1], 3, 1e-12) && close_to(b[2], -1, 1e-12),
          "3x3 solution wrong: %g %g %g", b[0], b[1], b[2]);
}

static void test_lu_random(void)
{
    const int n = 60;
    double *a = malloc(sizeof(double) * n * n), *a0 = malloc(sizeof(double) * n * n);
    double *x = malloc(sizeof(double) * n), *b = malloc(sizeof(double) * n);
    int *piv = malloc(sizeof(int) * n);
    srand(42);
    for (int i = 0; i < n * n; i++)
        a0[i] = a[i] = (double)rand() / RAND_MAX - 0.5;
    for (int i = 0; i < n; i++) {
        x[i] = (double)rand() / RAND_MAX;
        b[i] = 0;
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            b[i] += a0[i * n + j] * x[j];
    CHECK(lu_factor(a, n, piv) == 0, "random 60x60 reported singular");
    lu_solve(a, n, piv, b);
    double worst = 0;
    for (int i = 0; i < n; i++)
        worst = fmax(worst, fabs(b[i] - x[i]));
    CHECK(worst < 1e-9, "random 60x60 error %g", worst);
    free(a); free(a0); free(x); free(b); free(piv);
}

static void test_lu_singular(void)
{
    double a[4] = {1, 2, 2, 4};          /* row 2 = 2 x row 1 */
    int piv[2];
    CHECK(lu_factor(a, 2, piv) != 0, "singular matrix not detected");
}

static void test_values(void)
{
    double v;
    CHECK(!parse_value("1k", &v) && close_to(v, 1e3, 1e-12), "1k -> %g", v);
    CHECK(!parse_value("4.7u", &v) && close_to(v, 4.7e-6, 1e-12), "4.7u -> %g", v);
    CHECK(!parse_value("2meg", &v) && close_to(v, 2e6, 1e-12), "2meg -> %g", v);
    CHECK(!parse_value("10pF", &v) && close_to(v, 1e-11, 1e-12), "10pF -> %g", v);
    /* the classic SPICE trap: M means milli, not mega */
    CHECK(!parse_value("1M", &v) && close_to(v, 1e-3, 1e-12), "1M -> %g", v);
    CHECK(!parse_value("1e-3", &v) && close_to(v, 1e-3, 1e-12), "1e-3 -> %g", v);
    CHECK(parse_value("abc", &v) != 0, "abc should fail");
}

static void test_diode_derivative(void)
{
    Model m = {"d", MOD_D, 1e-14, 1.0, 0, 0, 0};
    for (double vd = -1.0; vd <= 0.8; vd += 0.1) {
        double i1, g1, i2, g2, id, gd, h = 1e-6;
        diode_eval(&m, vd, &id, &gd);
        diode_eval(&m, vd + h, &i1, &g1);
        diode_eval(&m, vd - h, &i2, &g2);
        double numeric = (i1 - i2) / (2 * h);
        CHECK(close_to(gd, numeric, 1e-5) || fabs(gd - numeric) < 1e-15,
              "diode gd %g vs numeric %g at %g V", gd, numeric, vd);
    }
}

static void test_pulse(void)
{
    Source s = {SRC_PULSE, 0, {0, 5, 1e-6, 1e-9, 1e-9, 4e-6, 10e-6}, 0, NULL, NULL};
    CHECK(source_value(&s, 0.5e-6, 1e-9, 1e-3) == 0, "before delay");
    CHECK(close_to(source_value(&s, 1e-6 + 0.5e-9, 1e-9, 1e-3), 2.5, 1e-9), "mid-rise");
    CHECK(source_value(&s, 3e-6, 1e-9, 1e-3) == 5, "high");
    CHECK(source_value(&s, 8e-6, 1e-9, 1e-3) == 0, "low");
    CHECK(source_value(&s, 13e-6, 1e-9, 1e-3) == 5, "second period high");
}

#define TMP_CIR "test_core.tmp.cir"
#define TMP_CSV "test_core.tmp.csv"

static char err[512];

static int parse_text(const char *text, Circuit *c)
{
    FILE *f = fopen(TMP_CIR, "w");
    fputs(text, f);
    fclose(f);
    return parse_netlist(TMP_CIR, c, err, sizeof err);
}

/* Operating point of a netlist; returns the voltage of node number `node`, or NaN. */
static double op_voltage(const char *text, int node)
{
    Circuit c;
    Stats st = {0, 0, 0};
    Options o = default_options();
    double x[16], v = NAN;
    if (!parse_text(text, &c) && !dc_operating_point(&c, &o, x, &st, err, sizeof err))
        v = x[node - 1];
    circuit_free(&c);
    return v;
}

static void test_diode_op(void)
{
    /* the current through R must equal the diode current at the solved voltage */
    const double volts[] = {0.3, 1, 5, 48, 400};
    Model m = {"dm", MOD_D, 1e-14, 1.0, 0, 0, 0};
    for (int k = 0; k < 5; k++) {
        char text[200];
        double id, gd;
        snprintf(text, sizeof text, "t\nV1 in 0 %g\nR1 in out 1k\nD1 out 0 dm\n.model dm d(is=1e-14)\n", volts[k]);
        double v = op_voltage(text, 2);
        diode_eval(&m, v, &id, &gd);
        CHECK(fabs((volts[k] - v) / 1e3 - id) < 1e-3 * volts[k] / 1e3, "%g V source: diode at %g V", volts[k], v);
    }
}

static void test_diode_between_high_nodes(void)
{
    /* 0.1 % of 42 V is 42 mV, far too loose for the 0.7 V diode between the nodes */
    Model m = {"dm", MOD_D, 1e-14, 1.0, 0, 0, 0};
    const char *text = "t\nV1 in 0 42\nR1 in out 3.9k\nD1 in out dm\nR2 out 0 1k\n.model dm d(is=1e-14)\n";
    double v = op_voltage(text, 2), id, gd;
    diode_eval(&m, 42 - v, &id, &gd);
    CHECK(close_to(v / 1e3, (42 - v) / 3.9e3 + id, 1e-3), "diode current %g A at %g V", id, 42 - v);
}

static void test_op_sources(void)
{
    CHECK(op_voltage("t\nV1 a 0 dc 3 pulse(0 5 0 1n 1n 1u 2u)\nR1 a 0 1k\n", 1) == 3, "dc value beats the waveform");
    CHECK(op_voltage("t\nV1 a 0 pulse(0 5 0 0 0 1u 2u)\nR1 a 0 1k\n", 1) == 0, "zero-width edge starts at v1");
    CHECK(isnan(op_voltage("t\nV1 a 0 1e300\nE1 b 0 a 0 1e300\nR1 b 0 1k\n", 2)), "overflow must be an error");
    CHECK(isnan(op_voltage("title only\n", 1)), "empty circuit must be an error");
}

static void test_parser(void)
{
    Circuit c;
    CHECK(!parse_text("t\nV1 a 0 pwl(0 0\n\n  * comment\n + 1m 5)\nR1 a 0 1k\n.END\nR2 a 0 1k\n", &c)
              && c.nel == 2 && c.el[0].src.npwl == 2, "continuation, comment, .END: %s", err);
    circuit_free(&c);

    char *text = malloc(40000);
    int k = sprintf(text, "t\nV1 a 0 pwl(");
    for (int i = 0; i < 2000; i++)
        k += sprintf(text + k, "%du %d ", i, i);
    sprintf(text + k, ")\nR1 a 0 1k\n");
    CHECK(!parse_text(text, &c) && c.el[0].src.npwl == 2000, "2000-point pwl: %s", err);
    circuit_free(&c);
    free(text);

    /* each of these would change the answer if it were skipped */
    const char *bad[] = {
        "C1 a 0 1u ic=5", "D1 a 0 dm 10\n.model dm d", "R1 a 0 1k\nR1 a 0 1k", "R1 a 0 nan", "R1 a 0 0",
        ".ic v(a)=5", ".param x=1", ".subckt s a b", ".tran 1u 1m uic", ".tran 0 1m", ".tran 1u 1m 2m",
        ".model dm d(is 1e-9)", ".model dm d(is=0)", ".model sm sw(ron=0)", "D1 a 0 nomodel", "M1 d g s b nmos",
        "V1 a 0 pwl(0 0 1m)", "V1 a 0 pwl(0 0 2m 5 1m 3)", "V1 a 0 sin(0 1 1k 0 0 90)",
    };
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) {
        char line[200];
        snprintf(line, sizeof line, "t\n%s\n", bad[i]);
        CHECK(parse_text(line, &c) != 0, "accepted: %s", bad[i]);
        circuit_free(&c);
    }
}

static void test_corners(void)
{
    /* 20000 periods with 4 corners each: none may be lost, and time must always advance */
    Source s = {SRC_PULSE, 0, {0, 1, 0, 1e-9, 1e-9, 100e-9, 1e-6}, 0, NULL, NULL};
    int n = 0;
    for (double t = 0, next; n < 100000; t = next, n++) {
        next = source_next_corner(&s, t, 1e-9, 1);
        if (next > 20e-3 * (1 + 1e-12) || next <= t)
            break;
    }
    CHECK(n == 80000, "%d corners, expected 80000", n);
}

static void test_transient(void)
{
    /* RC step response with tmax below tstep, compared with 1 - e^(-t/RC) */
    Circuit c;
    Stats st = {0, 0, 0};
    Options o = default_options();
    CHECK(!parse_text("t\nV1 in 0 pulse(0 1 0 1n 1n 10 20)\nR1 in out 1k\nC1 out 0 1u\n.tran 1m 5m 0 10u\n", &c),
          "parse: %s", err);
    FILE *f = fopen(TMP_CSV, "w+");
    CHECK(!transient(&c, &o, f, &st, err, sizeof err), "transient: %s", err);
    CHECK(st.steps >= 500, "tmax ignored: %ld steps", st.steps);
    rewind(f);
    char line[200];
    double t = 0, in, out, worst = 0;
    while (fgets(line, sizeof line, f))
        if (sscanf(line, "%lf,%lf,%lf", &t, &in, &out) == 3)
            worst = fmax(worst, fabs(out - (1 - exp(-t / 1e-3))));
    CHECK(close_to(t, 5e-3, 1e-9) && worst < 1e-4, "RC step: ends at %g s, max error %g V", t, worst);
    fclose(f);
    circuit_free(&c);

    Source damped = {SRC_SIN, 0, {0, 10, 1e3, 0, 1000}, 0, NULL, NULL};
    CHECK(close_to(source_value(&damped, 0.25e-3, 0, 0), 10 * exp(-0.25), 1e-12), "damped sine");
}

int main(void)
{
    test_lu_small();
    test_lu_random();
    test_lu_singular();
    test_values();
    test_diode_derivative();
    test_pulse();
    test_diode_op();
    test_diode_between_high_nodes();
    test_op_sources();
    test_parser();
    test_corners();
    test_transient();
    remove(TMP_CIR);
    remove(TMP_CSV);
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
