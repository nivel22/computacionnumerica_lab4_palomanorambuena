import matplotlib.pyplot as plt
from datos import leer_datos, guardar_tabla


# Tabla de diferencias divididas

def diferencias(x, y):
    n = len(x)
    tabla = []
    for i in range(n):
        tabla.append([0.0] * n)
        tabla[i][0] = y[i]
    for j in range(1, n):
        for i in range(n - j):
            tabla[i][j] = (tabla[i + 1][j - 1] - tabla[i][j - 1]) / (x[i + j] - x[i])
    return tabla


# Newton con los nodos en el orden elegido

def newton(x, tabla, t):
    valor = tabla[0][0]
    producto = 1
    for j in range(1, len(x)):
        producto *= t - x[j - 1]
        valor += tabla[0][j] * producto
    return valor


def estimar_lluvia(P):
    x = [54, 51, 45, 42, 39]
    y = [P[t] for t in x]
    return newton(x, diferencias(x, y), 48)


def main():
    P = leer_datos('lluvia_talca.csv')
    x = [39, 42, 45, 51, 54, 57]
    tabla = diferencias(x, [P[t] for t in x])
    filas = []
    for i in range(6):
        fila = [x[i]]
        for j in range(6):
            if i + j < 6:
                fila.append(f'{tabla[i][j]:.4f}')
            else:
                fila.append('')
        filas.append(fila)
        print(fila)
    guardar_tabla('p1_diferencias.csv', ['t_h', 'P_mm', 'orden1', 'orden2', 'orden3', 'orden4', 'orden5'], filas)
    estimado = estimar_lluvia(P)
    directo = newton(x[:5], diferencias(x[:5], [P[t] for t in x[:5]]), 48)
    producto = 1
    for t in x[:5]:
        producto *= 48 - t
    error_estimado = tabla[0][5] * producto
    error_real = 82.4 - estimado
    print(f'Newton regresivo: {estimado:.4f} mm')
    print(f'Newton progresivo: {directo:.4f} mm')
    print(f'Error estimado: {error_estimado:.4f} mm')
    print(f'Error real con signo: {error_real:.4f} mm')
    print(f'Error absoluto: {abs(error_real):.4f} mm')
    print(f'Error relativo: {abs(error_real)/82.4*100:.4f} %')
    puntos = [39 + i * 0.1 for i in range(151)]
    tabla4 = diferencias(x[:5], [P[t] for t in x[:5]])
    plt.plot(puntos, [newton(x[:5], tabla4, t) for t in puntos], label='Newton grado 4')
    plt.scatter(x[:5], [P[t] for t in x[:5]], label='Nodos')
    plt.scatter([48], [estimado], label='Estimado')
    plt.scatter([48], [82.4], label='Dato recuperado')
    plt.xlabel('Tiempo (h)')
    plt.ylabel('Lluvia acumulada (mm)')
    plt.legend()
    plt.tight_layout()
    plt.savefig('results/p1_newton.png')
    plt.close()


if __name__ == '__main__':
    main()
