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
    def f_liniowa(self, w, x0, x1):
        # y punktu o x = w leżącego na prostej przechodzącej przez (x0, 0) i (x1, 1)
        a = 1 / (x1-x0)
        b = -x0 * a
        # y = ax + b
        wartosc = (w - x0) / (x1 - x0)
        wart = a * w + b
        if wartosc > 1:
            return 1
        elif wartosc < 0:
            return 0

        return wartosc

    # rozmycie wejść
    def fuzzification(self, theta, x, dx, dtheta):

        if abs(theta) < np.pi / 6:
            lewo = self.f_liniowa(theta, -np.pi / 12, np.pi / 6)
            prawo = self.f_liniowa(theta, np.pi / 12, -np.pi / 6)
        else:
            lewo = 0
            prawo = 0

        if lewo == prawo:
            pion = 1
        else:
            pion = 1 - max(prawo, lewo)

        if abs(dtheta) < 0.5:
            dtheta_l = self.f_liniowa(dtheta, 0, 0.4)
            dtheta_p = self.f_liniowa(dtheta, 0, -0.4)
        else:
            dtheta_l = 0
            dtheta_p = 0

        lewo_wozek = self.f_liniowa(x, 15, -30)
        prawo_wozek = self.f_liniowa(x, -15, 30)

        dx_lewo = self.f_liniowa(dx, 0, -15)
        dx_prawo = self.f_liniowa(dx, 0, 15)

        fuzzied = {'wahadlo_lewo': lewo, 'wahadlo_prawo': prawo, 'wozek_lewo': lewo_wozek,
                   'wozek_prawo': prawo_wozek, 'predkosc_lewo': dtheta_l, 'predkosc_prawo': dtheta_p,
                   'wozek_w_lewo': dx_lewo, 'wozek_w_prawo': dx_prawo, 'pion': pion}
      #  print(f'fuzzied: {fuzzied}')
        return fuzzied

    def lub(self, a, b, c=0):
        return max(a, b, c)

    def oraz(self, a, b, c=1):
        return min(a, b, c)

    def dopelnienie(self, a):
        return 1 - a

    def fuzzy_set(self, wahadlo_lewo, wahadlo_prawo, wozek_lewo, wozek_prawo, predkosc_lewo, predkosc_prawo,
                  wozek_w_lewo, wozek_w_prawo, pion):
        # fl_duza = self.lub(self.oraz(wahadlo_lewo, wozek_prawo), wahadlo_lewo)
        # fl_mala = self.lub(self.lub(wahadlo_lewo, wozek_prawo), self.oraz(wahadlo_lewo, wozek_prawo))
        # fp_duza = self.lub(self.oraz(wahadlo_prawo, wozek_lewo), wahadlo_prawo)
        # fp_mala = self.lub(self.lub(wahadlo_prawo, wozek_lewo), self.oraz(wahadlo_prawo, wozek_lewo))
        # mocno w lewo
        fl_duza1 = wahadlo_lewo
        fl_duza2 = self.oraz(wozek_w_prawo, wahadlo_lewo, wozek_prawo)
        fl_duza = self.lub(fl_duza1, fl_duza2)

        # stoi:
        # fl_mala = self.lub(self.oraz(self.lub(wahadlo_lewo, wozek_prawo), wahadlo_lewo),wahadlo_lewo)
        # lekko w lewo
        fl_mala1 = self.oraz(wahadlo_lewo, wozek_prawo)
        fl_mala2 = self.oraz(wahadlo_prawo, wozek_lewo)
        fl_mala = self.lub(fl_mala1, fl_mala2)

        # mocno w prawo
        fp_duza1 = wahadlo_prawo
        fp_duza2 = self.oraz(wozek_w_lewo, wahadlo_prawo, wozek_lewo)
        fp_duza = self.lub(fp_duza1, fp_duza2)

        # lekko w prawo
        fp_mala1 = self.oraz(wahadlo_prawo, wozek_lewo)
        fp_mala2 = self.oraz(wahadlo_lewo, wozek_prawo)
        fp_mala = self.lub(fp_mala1, fp_mala2)
   #     print(f'Max: {max(fl_mala, fp_duza, fp_mala, fl_duza)}')
        # stoi:
        # fp_mala = self.lub(self.oraz(self.lub(wahadlo_prawo, wozek_lewo),wahadlo_prawo),wahadlo_prawo)
        mi = {'mi_mocno_w_lewo': fl_duza, 'mi_lekko_w_lewo': fl_mala, 'mi_lekko_w_prawo': fp_mala,
              'mi_mocno_w_prawo': fp_duza}
#        max_nazwa = max(mi, key=mi.get)
 #       print(max_nazwa)
       # print(f'mi {mi}')
        return mi

    def output_fuzzification(self):
        # lista takich list: [wartość F, waga?]
        o_flduza = list()
        o_flmala = list()
        o_fpmala = list()
        o_fpduza = list()
        for i in range(-170, -70, 10):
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
        for i in range(70, 171, 10):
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
        fuzz = self.fuzzification(theta, x, dx, dtheta)
        mi = self.fuzzy_set(fuzz['wahadlo_lewo'], fuzz['wahadlo_prawo'], fuzz['wozek_lewo'],
                            fuzz['wozek_prawo'], fuzz['predkosc_lewo'], fuzz['predkosc_prawo'],
                            fuzz['wozek_w_lewo'], fuzz['wozek_w_prawo'], fuzz['pion'])
        mi = list(mi.values())
        output = list((self.output_fuzzification()).values())
        sila = self.defuzzification(output, mi)
        if abs(theta) == 0.1:
            print(f'sila: {round(sila, 5)}')
            print(f'x: {round(x, 5)}')
            print(f'theta: {round(theta, 5)}')
            print(f'ygh: {self.fuzzification(theta, x, dx, dtheta)}')
        #print(f'theta: {theta}')
        return sila

    def rys(self):
        # Zakresy wartości
        theta_values = np.linspace(-np.pi / 2, np.pi / 2, 100)  # Kąt od -π/2 do π/2
        x_values = np.linspace(-100, 100, 100)  # Pozycja wózka od -100 do 100
        dx_values = np.linspace(-30, 30, 100)  # Prędkość wózka
        dtheta_values = np.linspace(-1, 1, 100)  # Prędkość kątowa wahadła

        # Generowanie wykresów na podstawie fuzzification

        # 1. Wahadlo_lewo i wahadlo_prawo w zależności od theta
        wahadlo_lewo_values = [self.fuzzification(theta, 0, 0, 0)['wahadlo_lewo'] for theta in theta_values]
        wahadlo_prawo_values = [self.fuzzification(theta, 0, 0, 0)['wahadlo_prawo'] for theta in theta_values]

        plt.plot(theta_values, wahadlo_lewo_values, label="wahadlo_lewo")
        plt.plot(theta_values, wahadlo_prawo_values, label="wahadlo_prawo")
        plt.title('Zależność wahadlo_lewo i wahadlo_prawo od theta')
        plt.xlabel('theta (rad)')
        plt.ylabel('Wartość')
        plt.grid(True)
        plt.legend()
        plt.show()

        # 2. Wozek_lewo i wozek_prawo w zależności od x
        wozek_lewo_values = [self.fuzzification(0, x, 0, 0)['wozek_lewo'] for x in x_values]
        wozek_prawo_values = [self.fuzzification(0, x, 0, 0)['wozek_prawo'] for x in x_values]

        plt.plot(x_values, wozek_lewo_values, label="wozek_lewo")
        plt.plot(x_values, wozek_prawo_values, label="wozek_prawo")
        plt.title('Zależność wozek_lewo i wozek_prawo od x')
        plt.xlabel('x (pozycja wózka)')
        plt.ylabel('Wartość')
        plt.grid(True)
        plt.legend()
        plt.show()

        # 3. Wozek_w_lewo i wozek_w_prawo w zależności od dx
        wozek_w_lewo_values = [self.fuzzification(0, 0, dx, 0)['wozek_w_lewo'] for dx in dx_values]
        wozek_w_prawo_values = [self.fuzzification(0, 0, dx, 0)['wozek_w_prawo'] for dx in dx_values]

        plt.plot(dx_values, wozek_w_lewo_values, label="wozek_w_lewo")
        plt.plot(dx_values, wozek_w_prawo_values, label="wozek_w_prawo")
        plt.title('Zależność wozek_w_lewo i wozek_w_prawo od dx')
        plt.xlabel('dx (prędkość wózka)')
        plt.ylabel('Wartość')
        plt.grid(True)
        plt.legend()
        plt.show()

        # 4. Predkosc_lewo i predkosc_prawo w zależności od dtheta
        predkosc_lewo_values = [self.fuzzification(0, 0, 0, dtheta)['predkosc_lewo'] for dtheta in dtheta_values]
        predkosc_prawo_values = [self.fuzzification(0, 0, 0, dtheta)['predkosc_prawo'] for dtheta in dtheta_values]

        plt.plot(dtheta_values, predkosc_lewo_values, label="predkosc_lewo")
        plt.plot(dtheta_values, predkosc_prawo_values, label="predkosc_prawo")
        plt.title('Zależność predkosc_lewo i predkosc_prawo od dtheta')
        plt.xlabel('dtheta (prędkość kątowa)')
        plt.ylabel('Wartość')
        plt.grid(True)
        plt.legend()
        plt.show()


if __name__ == '__main__':
    app = QtWidgets.QApplication(argv)
    argv.append('C:\\Users\\Użytkownik\\PycharmProjects\\regulator_rozmyty\\2.txt')
    if len(argv) > 1:
        ip = InvertedPendulum(f_name=argv[1])
    else:
        ip = InvertedPendulum(x0=90, dx0=0, theta0=0, dtheta0=0.1, ih=800, iw=1000, h_min=-80, h_max=80)
    #ip.rys()
    ip.run(sandbox=True)
    exit(app.exec())

