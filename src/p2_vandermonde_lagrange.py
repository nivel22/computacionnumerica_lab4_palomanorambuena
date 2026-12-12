import math
from datetime import datetime, timedelta
import matplotlib.pyplot as plt
from datos import leer_datos, guardar_tabla


# Eliminacion de Gauss y sustitucion hacia atras

def vandermonde(x, y):
    n = len(x)
    A = []
    for i in range(n):
        fila = []
        for j in range(n - 1, -1, -1):
            fila.append(x[i] ** j)
        fila.append(y[i])
        A.append(fila)
    for k in range(n - 1):
        # Busca un pivote distinto de cero
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    break
        for i in range(k + 1, n):
            factor = A[i][k] / A[k][k]
            for j in range(k, n + 1):
                A[i][j] -= factor * A[k][j]
    coef = [0.0] * n
    for i in range(n - 1, -1, -1):
        resto = A[i][n]
        for j in range(i + 1, n):
            resto -= A[i][j] * coef[j]
        coef[i] = resto / A[i][i]
    return coef


def evaluar(coef, t):
    valor = 0
    for i in range(len(coef)):
        valor += coef[i] * t ** (len(coef) - 1 - i)
    return valor


def lagrange(x, y, t):
    valor = 0
    for i in range(len(x)):
        base = 1
        for j in range(len(x)):
            if i != j:
                base *= (t - x[j]) / (x[i] - x[j])
        valor += y[i] * base
    return valor


def fecha(t):
    minutos = round(t * 24 * 60)
    return (datetime(2023, 6, 22) + timedelta(minutes=minutos)).strftime('%d-%m-%Y %H:%M') + ' GMT'


def main():
    Q = leer_datos('caudal_maule.csv')
    x = [0, 1, 2, 3]
    y = [Q[t] for t in x]
    coef = vandermonde(x, y)
    a, b, c, d = coef
    print('Coeficientes grado 3:', [f'{v:.4f}' for v in coef])
    print(f'Vandermonde en 2.5: {evaluar(coef, 2.5):.4f} m3/s')
    print(f'Lagrange en 2.5: {lagrange(x, y, 2.5):.4f} m3/s')
    A, B, C = 3*a, 2*b, c
    disc = B**2 - 4*A*C
    raices = [(-B + math.sqrt(disc))/(2*A), (-B - math.sqrt(disc))/(2*A)]
    print('Raices:', [f'{r:.4f}' for r in raices])
    for r in raices:
        if 0 <= r <= 3 and 6*a*r + 2*b < 0:
            t3 = r
    x2 = [1, 2, 3]
    coef2 = vandermonde(x2, [Q[t] for t in x2])
    t2 = -coef2[1] / (2*coef2[0])
    print('Coeficientes grado 2:', [f'{v:.4f}' for v in coef2])
    filas = []
    for grado, t, co in [(3, t3, coef), (2, t2, coef2)]:
        fila = [grado, f'{t:.4f}', f'{evaluar(co, t):.4f}', fecha(t)]
        filas.append(fila)
        print(fila)
    print(f'Diferencia de tiempo: {(t3-t2)*24:.4f} h')
    print(f'Diferencia de caudal: {evaluar(coef,t3)-evaluar(coef2,t2):.4f} m3/s')
    guardar_tabla('p2_peaks.csv', ['grado', 't_dias', 'Q_m3_s', 'fecha_GMT'], filas)
    puntos = [i/100 for i in range(301)]
    plt.plot(puntos, [evaluar(coef,t) for t in puntos], label='Grado 3')
    puntos2 = [1+i/100 for i in range(201)]
    plt.plot(puntos2, [evaluar(coef2,t) for t in puntos2], label='Grado 2')
    plt.scatter(x, y, label='Caudal diario')
    plt.scatter([t3,t2], [evaluar(coef,t3),evaluar(coef2,t2)], label='Maximos')
    plt.xlabel('Tiempo (dias)')
    plt.ylabel('Caudal (m3/s)')
    plt.legend()
    plt.tight_layout()
    plt.savefig('results/p2_peaks.png')
    plt.close()


if __name__ == '__main__':
    main()
