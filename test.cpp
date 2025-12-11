#include <math.h>
#include <iostream>
using namespace std;
#define nd 500

int n, halfn, kflag, i, kl, kr;
long double xi, h, eps, emax, e, mu1, mu2, beta1, beta2, df, dk, dq, sqk, del,
dk1, dk2, dk3;

void coef(long double* a, long double* d, long double* f) {
    for (int i = 1; i <= n; i++) a[i] = expl(-0.25L);   // k0 = e^(-1/4)
    for (int i = 0; i <= n; i++) {
        d[i] = 0.25L;             // q0 = 0.25
        f[i] = sinl(0.5L);        // f0 = sin(0.5)
    }
}

void progonka(long double* a, long double* b, long double* c, long double* f) {
    long double q;
    b[0] = b[0] / c[0];
    c[0] = f[0] / c[0];
    for (int i = 1; i <= n - 1; i++) {
        q = c[i] - a[i] * b[i - 1];
        b[i] = b[i] / q;
        c[i] = (f[i] + a[i] * c[i - 1]) / q;
    }
    f[n] = (f[n] + a[n] * c[n - 1]) / (c[n] - a[n] * b[n - 1]);
    for (int i = n - 1; i >= 0; i--) f[i] = b[i] * f[i + 1] + c[i];
}

void cds(long double* a, long double* b, long double* c, long double* d,
    long double* f, long double* y, long double* y2) {
    int js;
    long double em;
    js = 0;
    kflag = -1;
    while (kflag <= 0) {
        h = 1.0L / n;
        coef(a, d, f);

        if (kl == 0) {
            b[0] = 0.0;
            c[0] = 1.0;
            f[0] = mu1;
        }
        else {
            b[0] = a[1] / h;
            c[0] = b[0] + 0.5L * h * d[0] + beta1;
            f[0] = 0.5L * h * f[0] + mu1;
        }

        for (int i = 1; i <= n - 1; i++) {
            a[i] = a[i] / (h * h);
            b[i] = a[i + 1] / (h * h);
            c[i] = a[i] + b[i] + d[i];
        }

        if (kr == 0) {
            a[n] = 0.0;
            c[n] = 1.0;
            f[n] = mu2;
        }
        else {
            a[n] = a[n] / h;
            c[n] = a[n] + 0.5L * h * d[n] + beta2;
            f[n] = 0.5L * h * f[n] + mu2;
        }

        progonka(a, b, c, f);

        if (js == 1) {
            for (int i = 0; i <= n; i++) y[i] = f[i];
            em = 0.0;
            for (int i = 0; i <= halfn; i++) {
                e = fabsl(y[2 * i] - y2[i]);
                if (e > em) em = e;
            }
            if (em > 3.0L * eps) {
                for (int i = 0; i <= n; i++) y2[i] = y[i];
                n = n * 2;
                halfn = halfn * 2;
            }
            else kflag = 1;
        }
        else {
            n = n * 2;
            halfn = halfn * 2;
            js = 1;
            for (int i = 0; i <= n; i++) y2[i] = f[i];
        }
        if (n > nd) kflag = 2;
    }
}

void main() {
    long double* a, * b, * c, * d, * f, * y, * y2;
    a = new long double[nd]; b = new long double[nd];
    c = new long double[nd]; d = new long double[nd];
    f = new long double[nd]; y = new long double[nd];
    y2 = new long double[nd];

    n = 10;
    halfn = n / 2;
    eps = 0.001L;

    //u(0)=0, u(1)=1
    kl = 0; kr = 0;
    mu1 = 0.0L;
    mu2 = 1.0L;
    beta1 = 0.0L;
    beta2 = 0.0L;

    cds(a, b, c, d, f, y, y2);

    if (kflag == 1) {
        h = 1.0 / n;
        emax = 0.0;

        dk = expl(-0.25L);       // k(0.5)
        dq = 0.25L;              // q(0.5)
        df = sinl(0.5L);         // f(0.5)
        dk3 = sqrt(dq / dk);     
        del = expl(-dk3) - expl(dk3);  
        dk1 = (mu1 - df / dq) * expl(-dk3) - (mu2 - df / dq);
        dk2 = (mu2 - df / dq) - (mu1 - df / dq) * expl(dk3);

        for (int i = 0; i <= n; i++) {
            xi = i * h;
            y2[i] =
                (dk1 * expl(dk3 * xi)
                    + dk2 * expl(-dk3 * xi)) / del
                + df / dq;

            e = abs(y[i] - y2[i]);
            if (e > emax) emax = e;
        }

        cout.precision(10);
        cout << "emax= " << emax << endl;
    }
    else cout << "kflag = " << kflag << endl;

    system("pause");
}
