import numpy as np
from numpy import sin, cos, arctan2
from itertools import cycle
from sys import argv, exit
import pyqtgraph as pg
from pyqtgraph import QtCore, QtWidgets, QtGui
import matplotlib.pyplot as plt


class InvertedPendulum(QtWidgets.QWidget):
    '''Inicjalizacja stałych:
    M - masa wózka
    m - masa kulki
    l - długość ramienia wahadła

    Warunków początkowych:
    x0 - początkowe położenie wózka
    dx0 - początkowa prędkość wózka
    theta0 - początkowe położenie wahadla
    dtheta0 - początkowa prędkość wahadła

    Zakłócenia zewnętrznego:
    dis_cyc - zmienna odpowiada za to, czy zakłócenie jest zapętlone
    disruption - wartości zakłócenia w kolejnych chwilach czasowych

    Parametry planszy/obrazka:
    iw, ih - szerokość i wysokość obrazka
    x_max - maksymalna współrzędna pozioma (oś x jest symetryczna, więc minimalna wynosi -x_max)
    h_min - minialna współrzędna pionowa
    h_max - maksymalna współrzędna pionowa

    Powyższe dane są pobierane z pliku jeśli zmienna f_name nie jest pusta'''

    def plot_fuzzification(self):
        # Twoja funkcja output_fuzzification
        output = {
            'mocno_w_lewo': [[i, 1] for i in range(-170, -70, 10)] + [[i, -0.025 * i - 0.75] for i in range(-70, -30, 10)] + [[i, 0] for i in range(-30, -20, 10)] + [[i, 0] for i in range(-20, 0, 10)] + [[i, 0] for i in range(0, 20, 10)] + [[i, 0] for i in range(20, 30, 10)] + [[i, 0] for i in range(30, 70, 10)] + [[i, 0] for i in range(70, 171, 10)],
            'lekko_w_lewo': [[i, 0] for i in range(-170, -70, 10)] + [[i, 0.025 * i + 1.75] for i in range(-70, -30, 10)] + [[i, 1] for i in range(-30, -20, 10)] + [[i, -0.05 * i] for i in range(-20, 0, 10)] + [[i, 0] for i in range(0, 20, 10)] + [[i, 0] for i in range(20, 30, 10)] + [[i, 0] for i in range(30, 70, 10)] + [[i, 0] for i in range(70, 171, 10)],
            'lekko_w_prawo': [[i, 0] for i in range(-170, -70, 10)] + [[i, 0] for i in range(-70, -30, 10)] + [[i, 0] for i in range(-30, -20, 10)] + [[i, 0] for i in range(-20, 0, 10)] + [[i, 0.05 * i] for i in range(0, 20, 10)] + [[i, 1] for i in range(20, 30, 10)] + [[i, -0.025 * i + 1.75] for i in range(30, 70, 10)] + [[i, 0] for i in range(70, 171, 10)],
            'mocno_w_prawo': [[i, 0] for i in range(-170, -70, 10)] + [[i, 0] for i in range(-70, -30, 10)] + [[i, 0] for i in range(-30, -20, 10)] + [[i, 0] for i in range(-20, 0, 10)] + [[i, 0] for i in range(0, 20, 10)] + [[i, 0] for i in range(20, 30, 10)] + [[i, 0.025 * i - 0.75] for i in range(30, 70, 10)] + [[i, 1] for i in range(70, 171, 10)],
            'nie_ruszaj': [[i, 0] for i in range(-170, -70, 10)] + [[i, 0] for i in range(-70, -30, 10)] + [[i, 0] for i in range(-30, -20, 10)] + [[i, 0.05 * i +1] for i in range(-20, 0, 10)] + [[i, -0.05 * i + 1] for i in range(0, 20, 10)] + [[i, 0] for i in range(20, 30, 10)] + [[i, 0] for i in range(30, 70, 10)] + [[i, 0] for i in range(70, 171, 10)],
        }

        # Tworzenie wykresu
        plt.figure(figsize=(10, 6))

        # Rysowanie funkcji przynależności
        for key in output:
            x_values = [x[0] for x in output[key]]
            y_values = [x[1] for x in output[key]]
            plt.plot(x_values, y_values, label=key)

        # Dodanie tytułu i opisów
        plt.title("Funkcje przynależności")
        plt.xlabel("Wartość wejściowa")
        plt.ylabel("Przynależność")
        plt.grid(True)
        plt.legend(loc="best")

        # Wyświetlenie wykresu
        plt.show()


    def __init__(self, M=10, m=5, l=50, x0=0, theta0=0, dx0=0, dtheta0=0, dis_cyc=True, disruption=[0], iw=1000, ih=500,
                 x_max=100, h_min=0, h_max=100, f_name=None):
        if f_name:
            with open(f_name) as f_handle:
                lines = f_handle.readlines()
                init_cond = lines[0].split(' ')
                self.M, self.m, self.l, self.x0, self.theta0, self.dx0, self.dtheta0 = [float(el) for el in
                                                                                        init_cond[:7]]
                self.image_w, self.image_h, self.x_max, self.h_min, self.h_max = [int(el) for el in init_cond[-5:]]
                if lines[1].strip() == '1':
                    self.disruption = cycle([float(el) for el in lines[2].split(' ')])
                else:
                    self.disruption = iter([float(el) for el in lines[2].split(' ')])
        else:
            self.M, self.m, self.l, self.x0, self.theta0, self.dx0, self.dtheta0 = M, m, l, x0, theta0, dx0, dtheta0
            self.image_w, self.image_h, self.x_max, self.h_min, self.h_max = iw, ih, x_max, h_min, h_max
            if dis_cyc:
                self.disruption = cycle(disruption)
            else:
                self.disruption = iter(disruption)
        super(InvertedPendulum, self).__init__(parent=None)

    # Inicjalizacja obrazka
    def init_image(self):
        self.h_scale = self.image_h / (self.h_max - self.h_min)
        self.x_scale = self.image_w / (2 * self.x_max)
        self.hor = (self.h_max - 10) * self.h_scale
        self.c_w = 16 * self.x_scale
        self.c_h = 8 * self.h_scale
        self.r = 8
        self.x = self.x0
        self.theta = self.theta0
        self.dx = self.dx0
        self.dtheta = self.dtheta0
        self.setFixedSize(self.image_w, self.image_h)
        self.show()
        self.setWindowTitle("Inverted Pendulum")
        self.update()

    # Rysowanie wahadła i miarki
    def paintEvent(self, e):
        x, x_max, x_scale, theta = self.x, self.x_max, self.x_scale, self.theta
        hor, l, h_scale = self.hor, self.l, self.h_scale
        image_w, c_w, c_h, r, image_h, h_max, h_min = self.image_w, self.c_w, self.c_h, self.r, self.image_h, self.h_max, self.h_min
        painter = QtGui.QPainter(self)
        painter.setPen(pg.mkPen('k', width=2.0 * self.h_scale))
        painter.drawLine(0, int(hor), int(image_w), int(hor))
        painter.setPen(pg.mkPen((165, 42, 42), width=2.0 * self.x_scale))
        painter.drawLine(int(x_scale * (x + x_max)), int(hor), int(x_scale * (x + x_max - l * sin(theta))),
                         int(hor - h_scale * (l * cos(theta))))
        painter.setPen(pg.mkPen('b'))
        painter.setBrush(pg.mkBrush('b'))
        painter.drawRect(int(x_scale * (x + x_max) - c_w / 2), int(hor - c_h / 2), int(c_w), int(c_h))
        painter.setPen(pg.mkPen('r'))
        painter.setBrush(pg.mkBrush('r'))
        painter.drawEllipse(int(x_scale * (x + x_max - l * sin(theta) - r / 2)),
                            int(hor - h_scale * (l * cos(theta) + r / 2)), int(r * x_scale), int(r * h_scale))
        painter.setPen(pg.mkPen('k'))
        for i in np.arange(-x_max, x_max, x_max / 10):
            painter.drawText(int((i + x_max) * x_scale), int(image_h - 10), str(int(i)))
        for i in np.arange(h_min, h_max, (h_max - h_min) / 10):
            painter.drawText(0, int(image_h - (int(i) - h_min) * h_scale), str(int(i)))

    # Rozwiązanie równań mechaniki wahadła
    def solve_equation(self, F):
        l, m, M = self.l, self.m, self.M
        g = 9.81
        a11 = M + m
        a12 = -m * l * cos(self.theta)
        b1 = F - m * l * self.dtheta ** 2 * sin(self.theta)
        a21 = -cos(self.theta)
        a22 = l
        b2 = g * sin(self.theta)
        a = np.array([[a11, a12], [a21, a22]])
        b = np.array([b1, b2])
        sol = np.linalg.solve(a, b)
        return sol[0], sol[1]

    # Scałkowanie numeryczne przyśpieszenia, żeby uzyskać pozostałe parametry układu
    def count_state_params(self, F, dt=0.001):
        ddx, ddtheta = self.solve_equation(F)
        self.dx += ddx * dt
        self.x += self.dx * dt
        self.dtheta += ddtheta * dt
        self.theta += self.dtheta * dt
        self.theta = arctan2(sin(self.theta), cos(self.theta))

    # Uruchomienie symulacji
    # Zmienna sandbox mówi o tym, czy symulacja ma zostać przerwana w przypadku nieudanego sterowania -
    # - to znaczy takiego, które pozwoliło na zbyt duże wychylenia iksa lub na zbyt poziomo położenie wahadła
    def run(self, sandbox, frameskip=20):
        self.sandbox = sandbox
        self.frameskip = frameskip
        self.init_image()
        timer = QtCore.QTimer(self)
        timer.timeout.connect(self.single_loop_run)
        timer.start(1)

    # n - krotne obliczenie następnego stanu układu
    # Gdzie n - to frameskip
    def single_loop_run(self):
        for i in range(self.frameskip + 1):
            dis = next(self.disruption, 0)
            control = self.fuzzy_control(self.x, self.theta, self.dx, self.dtheta)
            F = dis + control
            self.count_state_params(F)
            if not self.sandbox:
                if self.x < -self.x_max or self.x > self.x_max or np.abs(self.theta) > np.pi / 3:
                    exit(1)
        self.update()

    # Regulator rozmyty, który trzeba zaimplementować
    # rozmycie wejść
    def fuzzification(self, theta, x, dtheta):
        lewo = 0.0
        prawo = 0.0

        if np.pi / 6 > theta > -np.pi / 6:

            lewo += (theta + np.pi / 12) / (np.pi / 12 + np.pi / 6)
            prawo -= (theta - np.pi / 12) / (np.pi / 12 + np.pi / 6)

            if lewo > 1:
                lewo = 1
            elif lewo < 0:
                lewo = 0
            if prawo > 1:
                prawo = 1
            elif prawo < 0:
                prawo = 0

        dtheta_p = 0
        dtheta_l = 0
        if -0.4 <= dtheta < -0.5:
            dtheta_p = 1
        elif 0.5 > dtheta >= 0.4:
            #przeciwnie do wskazowek
            dtheta_l = 1
        elif dtheta > 0 and dtheta < 0.5:
            dtheta_l = 2.5 * dtheta
        elif dtheta <= 0 and dtheta > -0.5:
            dtheta_p = -2.5 * dtheta

        lewo_wozek = 0.0
        prawo_wozek = 0.0

        prawo_wozek += (x + 15) / 45
        lewo_wozek -= (x - 15) / 45

        if prawo_wozek > 1:
            prawo_wozek = 1
        elif prawo_wozek < 0:
            prawo_wozek = 0
        if lewo_wozek > 1:
            lewo_wozek = 1
        elif lewo_wozek < 0:
            lewo_wozek = 0

        fuzzied = {'wahadlo_lewo': lewo, 'wahadlo_prawo': prawo, 'wozek_lewo': lewo_wozek,
                   'wozek_prawo': prawo_wozek, 'predkosc_lewo': dtheta_l, 'predkosc_prawo': dtheta_p}
      #  print(f'fuzzied: {fuzzied}')
        return fuzzied

    def lub(self, a, b, c=0):
        return max(a, b, c)

    def oraz(self, a, b, c=1):
        return min(a, b, c)

    def dopelnienie(self, a):
        return 1 - a

    def fuzzy_set(self, wahadlo_lewo, wahadlo_prawo, wozek_lewo, wozek_prawo, predkosc_lewo, predkosc_prawo):
        # fl_duza = self.lub(self.oraz(wahadlo_lewo, wozek_prawo), wahadlo_lewo)
        # fl_mala = self.lub(self.lub(wahadlo_lewo, wozek_prawo), self.oraz(wahadlo_lewo, wozek_prawo))
        # fp_duza = self.lub(self.oraz(wahadlo_prawo, wozek_lewo), wahadlo_prawo)
        # fp_mala = self.lub(self.lub(wahadlo_prawo, wozek_lewo), self.oraz(wahadlo_prawo, wozek_lewo))
        # mocno w lewo
        fl_duza1 = self.oraz(wahadlo_lewo, wozek_prawo, predkosc_lewo)
        fl_duza2 = wahadlo_lewo
        fl_duza = self.lub(fl_duza1, fl_duza2)

        # stoi:
        # fl_mala = self.lub(self.oraz(self.lub(wahadlo_lewo, wozek_prawo), wahadlo_lewo),wahadlo_lewo)
        #lekko w lewo
        fl_mala1 = self.oraz(predkosc_lewo, wozek_lewo)
        fl_mala2 = wahadlo_lewo
        fl_mala = self.lub(fl_mala1, fl_mala2)

        # mocno w prawo
        fp_duza1 = self.oraz(wahadlo_prawo, wozek_lewo, predkosc_prawo)
        fp_duza2 = wahadlo_prawo
        fp_duza = self.lub(fp_duza1, fp_duza2)

        # lekko w prawo
        fp_mala1 = self.oraz(predkosc_prawo, wozek_prawo)
        fp_mala2 = wahadlo_prawo
        fp_mala = self.lub(fp_mala1, fp_mala2)
        # stoi:
        # fp_mala = self.lub(self.oraz(self.lub(wahadlo_prawo, wozek_lewo),wahadlo_prawo),wahadlo_prawo)
        mi = {'mi_mocno_w_lewo': fl_duza, 'mi_lekko_w_lewo': fl_mala, 'mi_lekko_w_prawo': fp_mala,
              'mi_mocno_w_prawo': fp_duza}
       # print(f'mi {mi}')
        return mi

    def output_fuzzification(self):
        # lista takich list: [wartość F, waga?]
        o_flduza = list()
        o_flmala = list()
        o_fpmala = list()
        o_fpduza = list()
        for i in range(-150, -70, 10):
            o_flduza.append([i, 1])
            o_flmala.append([i, 0])
            o_fpmala.append([i, 0])
            o_fpduza.append([i, 0])
        for i in range(-70, -30, 10):
            o_fpmala.append([i, 0])
            o_fpduza.append([i, 0])
            o_flduza.append([i, -0.025 * i - 0.75])
            o_flmala.append([i, 0.025 * i + 1.75])
        for i in range(-30, -20, 10):
            o_fpmala.append([i, 0])
            o_fpduza.append([i, 0])
            o_flmala.append([i, 1])
            o_flduza.append([i, 0])
        for i in range(-20, 0, 10):
            o_fpmala.append([i, 0])
            o_fpduza.append([i, 0])
            o_flmala.append([i, -0.05 * i])
            o_flduza.append([i, 0])
        for i in range(0, 20, 10):
            o_fpmala.append([i, 0.05 * i])
            o_fpduza.append([i, 0])
            o_flmala.append([i, 0])
            o_flduza.append([i, 0])
        for i in range(20, 30, 10):
            o_fpmala.append([i, 1])
            o_fpduza.append([i, 0])
            o_flmala.append([i, 0])
            o_flduza.append([i, 0])
        for i in range(30, 70, 10):
            o_fpmala.append([i, -0.025 * i + 1.75])
            o_fpduza.append([i, 0.025 * i - 0.75])
            o_flmala.append([i, 0])
            o_flduza.append([i, 0])
        for i in range(70, 151, 10):
            o_fpmala.append([i, 0])
            o_fpduza.append([i, 1])
            o_flmala.append([i, 0])
            o_flduza.append([i, 0])

        output = {'mocno_w_lewo': o_flduza, 'lekko_w_lewo:': o_flmala, 'lekko_w_prawo': o_fpmala,
                  'mocno_w_prawo': o_fpduza}
       # print(f'output: {output}')
        return output

    def defuzzification(self, output_lista, mi_lista):
        licznik = 0
        mianownik = 0
        kontur = list()
        for i in range(len(output_lista[0])):
            a = list()
            for j in range(len(output_lista)):
                # obcięcie składowych wykresu wyjścia - minimum z rozmytego wyjścia i wartości f. przynależności
                output_lista[j][i][1] = min(output_lista[j][i][1], mi_lista[j])
                a.append([output_lista[j][i][0], output_lista[j][i][1]])
            # kontur wykresu wyjścia - maksimum z obciętych składowych wykresu wyjścia
            # kontur [wartoscF, waga]
            kontur.append([a[0][0], max(a[0][1], a[1][1], a[2][1], a[3][1])])

            licznik += kontur[i][0] * kontur[i][1]
            mianownik += kontur[i][1]
            # print(f'ou: {output_lista[j][i]}')
            # print(f'licznik: {licznik}')
            # print(f'mianownik: {mianownik}')
       # print(f'kontur: {kontur}')
      #  print(f'licznik: {licznik}, mianownik: {mianownik}')
        if mianownik == 0:
            return 0
        sila = round(licznik / mianownik, 5)
        return sila

    def fuzzy_control(self, x, theta, dx, dtheta):
        # print(theta*180/(np.pi))
        fuzz = self.fuzzification(theta, x, dtheta)
        mi = self.fuzzy_set(fuzz['wahadlo_lewo'], fuzz['wahadlo_prawo'], fuzz['wozek_lewo'],
                            fuzz['wozek_prawo'], fuzz['predkosc_lewo'], fuzz['predkosc_prawo'])
        mi = list(mi.values())
        output = list((self.output_fuzzification()).values())
        sila = self.defuzzification(output, mi)
        if abs(theta) == 0.1:
            print(f'sila: {sila}')
            print(f'x: {x}')
            print(f'theta: {theta}')
        #print(f'theta: {theta}')
        return sila


if __name__ == '__main__':
    app = QtWidgets.QApplication(argv)
    argv.append('C:\\Users\\Użytkownik\\PycharmProjects\\regulator_rozmyty\\2.txt')
    if len(argv) > 1:
        ip = InvertedPendulum(f_name=argv[1])
    else:
        ip = InvertedPendulum(x0=90, dx0=0, theta0=0, dtheta0=0.1, ih=800, iw=1000, h_min=-80, h_max=80)
    ip.run(sandbox=True)
    exit(app.exec())

# duze oscylacje dla 2, ale wokol 0
# # mocno w lewo
#         fl_duza1 = wahadlo_lewo
#         fl_duza2 = 0
#         fl_duza = self.lub(fl_duza1, fl_duza2)
#
#         # stoi:
#         # fl_mala = self.lub(self.oraz(self.lub(wahadlo_lewo, wozek_prawo), wahadlo_lewo),wahadlo_lewo)
#         # lekko w lewo
#         fl_mala1 = self.oraz(wahadlo_lewo, wozek_prawo)
#         fl_mala2 = self.oraz(wahadlo_prawo, wozek_lewo)
#         fl_mala = self.lub(fl_mala1, fl_mala2)
#
#         # mocno w prawo
#         fp_duza1 = wahadlo_prawo
#         fp_duza2 = 0
#         fp_duza = self.lub(fp_duza1, fp_duza2)
#
#         # lekko w prawo
#         fp_mala1 = self.oraz(wahadlo_prawo, wozek_lewo)
#         fp_mala2 = self.oraz(wahadlo_lewo, wozek_prawo)
#         fp_mala = self.lub(fp_mala1, fp_mala2)