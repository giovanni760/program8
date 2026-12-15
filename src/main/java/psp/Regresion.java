package psp;

import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Scanner;

/**
 * PSP Programa 8: regresión múltiple de tres variables.
 * Calcula beta0..beta3 con eliminación de Gauss, la estimación
 * z = b0 + b1*w + b2*x + b3*y y el intervalo de predicción al 70 %.
 */
public class Regresion {

    /** Resultado de la regresión. */
    public static class Resultado {
        public double beta0, beta1, beta2, beta3;
        public double proyectadas, rango, upi, lpi, sigma, t;
    }

    // ---------- Gauss ----------
    public static double[] resolverGauss(double[][] a, double[] b) {
        int n = b.length;
        double[][] m = new double[n][n + 1];
        for (int i = 0; i < n; i++) {
            System.arraycopy(a[i], 0, m[i], 0, n);
            m[i][n] = b[i];
        }
        for (int i = 0; i < n; i++) {
            int k = i;
            for (int j = i + 1; j < n; j++) {
                if (Math.abs(m[j][i]) > Math.abs(m[k][i])) k = j;
            }
            if (Math.abs(m[k][i]) < 1e-12) {
                throw new IllegalArgumentException("El sistema no tiene solución única");
            }
            double[] tmp = m[i]; m[i] = m[k]; m[k] = tmp;
            double piv = m[i][i];
            for (int c = i; c <= n; c++) m[i][c] /= piv;
            for (int r = i + 1; r < n; r++) {
                double f = m[r][i];
                for (int c = i; c <= n; c++) m[r][c] -= f * m[i][c];
            }
        }
        double[] x = new double[n];
        for (int i = n - 1; i >= 0; i--) {
            double s = m[i][n];
            for (int j = i + 1; j < n; j++) s -= m[i][j] * x[j];
            x[i] = s;
        }
        return x;
    }

    // ---------- Distribución t ----------
    private static double densidadT(double x, double dof) {
        double c = gamma((dof + 1) / 2) / (Math.sqrt(dof * Math.PI) * gamma(dof / 2));
        return c * Math.pow(1 + x * x / dof, -(dof + 1) / 2);
    }

    /** Función gamma (Lanczos). */
    static double gamma(double z) {
        if (z < 0.5) return Math.PI / (Math.sin(Math.PI * z) * gamma(1 - z));
        z -= 1;
        double[] g = {0.99999999999980993, 676.5203681218851, -1259.1392167224028,
                771.32342877765313, -176.61502916214059, 12.507343278686905,
                -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7};
        double x = g[0];
        for (int i = 1; i < 9; i++) x += g[i] / (z + i);
        double t = z + 7.5;
        return Math.sqrt(2 * Math.PI) * Math.pow(t, z + 0.5) * Math.exp(-t) * x;
    }

    /** Área de 0 a x bajo la t de Student (regla de Simpson). */
    static double areaT(double x, int dof) {
        int n = 2000;
        double h = x / n;
        double s = densidadT(0, dof) + densidadT(x, dof);
        for (int i = 1; i < n; i++) {
            s += densidadT(i * h, dof) * (i % 2 == 1 ? 4 : 2);
        }
        return s * h / 3;
    }

    /** x tal que el área de 0 a x es p (p = 0.35 para el intervalo al 70 %). */
    public static double tInversa(double p, int dof) {
        double lo = 0, hi = 1;
        while (areaT(hi, dof) < p) hi *= 2;
        for (int i = 0; i < 60; i++) {
            double mid = (lo + hi) / 2;
            if (areaT(mid, dof) < p) lo = mid; else hi = mid;
        }
        return (lo + hi) / 2;
    }

    // ---------- Regresión ----------
    /** datos: filas {w, x, y, z}. */
    public static Resultado calcular(double[][] datos, double wk, double xk, double yk) {
        int n = datos.length;
        if (n < 5) {
            throw new IllegalArgumentException("Se necesitan al menos 5 programas (dof = n-4 > 0)");
        }
        double[][] f = new double[n][4];
        double[] z = new double[n];
        for (int i = 0; i < n; i++) {
            f[i][0] = 1; f[i][1] = datos[i][0]; f[i][2] = datos[i][1]; f[i][3] = datos[i][2];
            z[i] = datos[i][3];
        }
        double[][] xtx = new double[4][4];
        double[] xtz = new double[4];
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                for (int r = 0; r < n; r++) xtx[i][j] += f[r][i] * f[r][j];
            }
            for (int r = 0; r < n; r++) xtz[i] += f[r][i] * z[r];
        }
        double[] b = resolverGauss(xtx, xtz);

        Resultado res = new Resultado();
        res.beta0 = b[0]; res.beta1 = b[1]; res.beta2 = b[2]; res.beta3 = b[3];
        res.proyectadas = b[0] + b[1] * wk + b[2] * xk + b[3] * yk;

        int dof = n - 4;
        double sse = 0;
        for (int r = 0; r < n; r++) {
            double pred = b[0] + b[1] * f[r][1] + b[2] * f[r][2] + b[3] * f[r][3];
            sse += (z[r] - pred) * (z[r] - pred);
        }
        res.sigma = Math.sqrt(sse / dof);

        // Término PSP: 1 + 1/n + suma de (xk-prom)^2 / sum(xi-prom)^2
        double h = 1.0 / n;
        double[] k = {wk, xk, yk};
        for (int c = 0; c < 3; c++) {
            double prom = 0;
            for (int r = 0; r < n; r++) prom += f[r][c + 1];
            prom /= n;
            double den = 0;
            for (int r = 0; r < n; r++) den += Math.pow(f[r][c + 1] - prom, 2);
            h += Math.pow(k[c] - prom, 2) / den;
        }
        res.t = tInversa(0.35, dof);
        res.rango = res.t * res.sigma * Math.sqrt(1 + h);
        res.upi = res.proyectadas + res.rango;
        res.lpi = res.proyectadas - res.rango;
        return res;
    }

    // ---------- Casos de prueba ----------
    public static final double[][] TABLA1 = {
        {345, 65, 23, 31.4}, {168, 18, 18, 14.6}, {94, 0, 0, 6.4},
        {187, 185, 98, 28.3}, {621, 87, 10, 42.1}, {255, 0, 0, 15.3}};
    public static final double[][] TABLA3 = {
        {1142, 1060, 325, 201}, {863, 995, 98, 98}, {1065, 3205, 23, 162},
        {554, 120, 0, 54}, {983, 2896, 120, 138}, {256, 485, 88, 61}};

    static void imprimir(String titulo, double[][] datos, double w, double x, double y) {
        Resultado r = calcular(datos, w, x, y);
        System.out.println("===== " + titulo + " =====");
        System.out.println(String.format(Locale.US, "wk = %.0f, xk = %.0f, yk = %.0f", w, x, y));
        System.out.println(String.format(Locale.US, "beta0 = %.5f", r.beta0));
        System.out.println(String.format(Locale.US, "beta1 = %.5f", r.beta1));
        System.out.println(String.format(Locale.US, "beta2 = %.5f", r.beta2));
        System.out.println(String.format(Locale.US, "beta3 = %.5f", r.beta3));
        System.out.println(String.format(Locale.US, "Horas proyectadas = %.2f", r.proyectadas));
        System.out.println(String.format(Locale.US, "UPI (70%%) = %.2f", r.upi));
        System.out.println(String.format(Locale.US, "LPI (70%%) = %.2f", r.lpi));
        System.out.println();
    }

    static void test1() { imprimir("Test 1 (Tabla 1)", TABLA1, 185, 150, 45); }
    static void test2() { imprimir("Test 2 (Tabla 3)", TABLA3, 650, 3000, 155); }
    static void todos() { test1(); test2(); }

    static void datosPropios(Scanner sc) {
        System.out.println("Datos historicos: una linea por programa 'w x y z' (linea vacia para terminar)");
        List<double[]> lista = new ArrayList<>();
        while (sc.hasNextLine()) {
            String linea = sc.nextLine().trim().replace(",", "");
            if (linea.isEmpty()) break;
            String[] p = linea.split("\\s+");
            double[] fila = new double[4];
            for (int i = 0; i < 4; i++) fila[i] = Double.parseDouble(p[i]);
            lista.add(fila);
        }
        System.out.print("wk: ");
        double w = Double.parseDouble(sc.nextLine().trim());
        System.out.print("xk: ");
        double x = Double.parseDouble(sc.nextLine().trim());
        System.out.print("yk: ");
        double y = Double.parseDouble(sc.nextLine().trim());
        imprimir("Datos propios", lista.toArray(new double[0][]), w, x, y);
    }

    /**
     * Uso:
     *   java -jar programa8-1.0.jar          -> menu interactivo
     *   java -jar programa8-1.0.jar todos    -> ejecuta ambos tests sin preguntar (Jenkins)
     *   java -jar programa8-1.0.jar 1 | 2    -> ejecuta solo ese test
     */
    public static void main(String[] args) {
        if (args.length > 0) {
            switch (args[0].toLowerCase()) {
                case "1": test1(); break;
                case "2": test2(); break;
                case "todos": case "all": todos(); break;
                default:
                    System.out.println("Argumento no valido: " + args[0] + " (usa 1, 2 o todos)");
                    System.exit(1);
            }
            return;
        }

        Scanner sc = new Scanner(System.in).useLocale(Locale.US);
        while (true) {
            System.out.println("=== Programa 8 - Regresion multiple ===");
            System.out.println("1) Test 1 (Tabla 1)");
            System.out.println("2) Test 2 (Tabla 3)");
            System.out.println("3) Todos los tests");
            System.out.println("4) Ingresar datos propios");
            System.out.println("0) Salir");
            System.out.print("Opcion: ");
            if (!sc.hasNextLine()) {      // sin entrada (p. ej. CI): mostrar todo y salir
                System.out.println();
                todos();
                return;
            }
            String op = sc.nextLine().trim();
            System.out.println();
            switch (op) {
                case "1": test1(); break;
                case "2": test2(); break;
                case "3": todos(); break;
                case "4": datosPropios(sc); break;
                case "0": return;
                default: System.out.println("Opcion no valida\n");
            }
        }
    }
}
