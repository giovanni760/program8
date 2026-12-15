package psp;

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;

class RegresionTest {
    static final double[][] TABLA1 = Regresion.TABLA1;
    static final double[][] TABLA3 = Regresion.TABLA3;

    @Test
    void gaussEjemploPdf() {
        double[] r = Regresion.resolverGauss(new double[][]{{2, 3}, {3, 6}}, new double[]{8, 15});
        assertEquals(1, r[0], 1e-9);
        assertEquals(2, r[1], 1e-9);
    }

    @Test
    void tInversaDof2() {
        assertEquals(1.386, Regresion.tInversa(0.35, 2), 1e-3);
    }

    @Test
    void tabla1() {
        Regresion.Resultado r = Regresion.calcular(TABLA1, 185, 150, 45);
        assertEquals(0.56645, r.beta0, 1e-4);
        assertEquals(0.06533, r.beta1, 1e-4);
        assertEquals(0.008719, r.beta2, 1e-4);
        assertEquals(0.15105, r.beta3, 1e-4);
        assertEquals(20.76, r.proyectadas, 0.01);
        assertEquals(26.89, r.upi, 0.02);
        assertEquals(14.63, r.lpi, 0.02);
    }

    @Test
    void tabla3() {
        Regresion.Resultado r = Regresion.calcular(TABLA3, 650, 3000, 155);
        assertEquals(6.7013, r.beta0, 1e-3);
        assertEquals(0.0784, r.beta1, 1e-3);
        assertEquals(0.0150, r.beta2, 1e-3);
        assertEquals(0.2461, r.beta3, 1e-3);
        assertEquals(140.9, r.proyectadas, 0.05);
        assertEquals(179.7, r.upi, 0.1);
        assertEquals(102.1, r.lpi, 0.1);
    }

    @Test
    void pocosDatos() {
        double[][] pocos = {TABLA1[0], TABLA1[1], TABLA1[2], TABLA1[3]};
        assertThrows(IllegalArgumentException.class, () -> Regresion.calcular(pocos, 1, 1, 1));
    }
}
