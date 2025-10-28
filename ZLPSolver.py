from json import load
from fonts import Fonts


def variables_str_repr(a: list[float]) -> str:
    """
    Возвращает "красивый" вывод линейного выражения с переменными xi.

    :param a: Список коэффициентов линейного выражения с переменными xi.
    :return: Строковая запись линейного выражения с переменными xi.
    """
    s = ''
    for i in range(len(a)):
        if s == '':
            if a[i] == 1:
                s += f'x{i + 1}'
            elif a[i] == -1:
                s += f'-x{i + 1}'
            elif a[i] != 0:
                s += f'{a[i]}x{i + 1}'
        else:
            if a[i] == 1:
                s += f' + x{i + 1}'
            elif a[i] == -1:
                s += f' - x{i + 1}'
            elif a[i] > 0:
                s += f' + {a[i]}x{i + 1}'
            elif a[i] < 0:
                s += f' - {-a[i]}x{i + 1}'
    return s


def return_zlp(problem_type: str, w: list[float], a: list[list[float]], b: list[float], signs: list[str],
               non_negative_vars: list[int], negative_vars: dict[int, list[int]]) -> str:
    """
    Возвращает "красивый" строковый вывод текущей ЗЛП.
    """
    s = f'W(x) = {variables_str_repr(w)} -> {problem_type}\nпри условиях:\n'
    for i in range(len(a)):
        s += f'\t{variables_str_repr(a[i])} {signs[i]} {b[i]},\n'
    if non_negative_vars == [False] * len(w):
        s += 'ограничений на переменные не установлено'
    elif non_negative_vars == [True] * len(w):
        s += 'все переменные неотрицательны'
    else:
        s += (f'ограничения на переменные:\n\t{", ".join([f"x{i + 1}" for i in range(len(w)) if non_negative_vars[i]])}'
              f' >= 0')
    if negative_vars != {}:
        s += f',\nпри этом:\n\t' + ",\n\t".join(
            [f"x{negative_vars[i][0]} = max(x{i}, 0), x{negative_vars[i][1]} = max(-x{i}, 0)"
             for i in negative_vars.keys()]
        )
    return s + '.'


class ZLPSolver:
    def __init__(self, zlp_filename: str) -> None:
        """
        Инициализация переменных.

        :param zlp_filename: Имя json-файла, содержащего ЗЛП.
        """
        self.zlp_filename = zlp_filename

        self.problem_type: str = ''
        self.w: list[float] = []
        self.a: list[list[float]] = []
        self.b: list[float] = []
        self.signs: list[str] = []
        self.non_negative_variables: list[bool] = []
        self.eps: float = 0
        self.m: int = 0

        self.restriction_number: int = 0
        self.var_number: int = 0
        self.negative_variables: dict[int, list[int]] = {}
        self.bas: list[int] = []
        self.t: list[list[float]] = []
        self.canonic_w: list[float] = []

        self.was_max: bool = False

        self.read_zlp()

    def is_zero(self, x: float) -> bool:
        """
        Проверка чисел на ноль с заданной точностью eps.
        :param x: Число, которое нужно проверить.
        :return: Результат сравнения числа с нулем.
        """
        return abs(x) <= self.eps

    def clean_small(self, x: float) -> float:
        """
        Зануляет очень малые величины для численной стабильности.
        :param x: Число, которое можно занулить.
        :return: 0, если число малое с заданной точность eps, иначе само число.
        """
        return 0 if self.is_zero(x) else x

    def read_zlp(self) -> None:
        """
        Чтение ЗЛП из json-файла.
        """
        with open(self.zlp_filename, 'r') as f:
            zlp = load(f)

        self.problem_type = zlp['problem_type']
        self.w, self.a, self.b = zlp['w'], zlp['a'], zlp['b']
        self.signs = zlp['signs']
        self.non_negative_variables = zlp['non_negative_variables']
        self.eps = zlp['epsilon']

        self.restriction_number = len(self.signs)
        self.var_number = len(self.non_negative_variables)

    def change_w_type(self) -> None:
        """
        Если исходно стояла максимизация, переводим к минимизации: умножаем цель на -1.
        """
        if self.problem_type == 'max':
            self.problem_type = 'min'
            self.was_max = True
            for i in range(len(self.w)):
                self.w[i] *= -1

    def restrictions_to_equals(self) -> None:
        """
        Неравенства в ограничениях переводим в равенства добавлением избыточных переменных.
        """
        for i in range(self.restriction_number):
            if self.signs[i] != '=':
                for j in range(self.restriction_number):
                    self.a[j].append(0)
                if self.signs[i] == '<=':
                    self.a[i][-1] = 1
                else:
                    self.a[i][-1] = -1
                self.non_negative_variables.append(True)
                self.var_number += 1
                self.signs[i] = '='
                self.w.append(0)

    def b_to_non_negative(self) -> None:
        """
        Если правая часть отрицательная, умножаем ограничение на -1.
        """
        for i in range(self.restriction_number):
            if self.b[i] < 0:
                self.b[i] *= -1
                for j in range(self.var_number):
                    self.a[i][j] *= -1

    def free_variables_to_non_negative(self) -> None:
        """
        Свободные переменные заменяем разностью двух неотрицательных: xi = xi+ - xi-.
        """
        for i in range(self.var_number):
            if not self.non_negative_variables[i]:
                self.negative_variables[i + 1] = [self.var_number, self.var_number + 1]

                self.var_number += 2
                self.w += [self.w[i], -self.w[i]]
                self.w[i] = 0

                for j in range(self.restriction_number):
                    self.a[j] += [self.a[j][i], -self.a[j][i]]
                    self.a[j][i] = 0

                self.non_negative_variables += [True, True]

    def zlp_to_canonical_form(self) -> None:
        """
        Приведение к каноническому виду.
        """
        self.change_w_type()
        self.restrictions_to_equals()
        self.b_to_non_negative()
        self.free_variables_to_non_negative()

    def auxiliary_task_form(self) -> None:
        """
        Формируем стартовый базис (единичные столбцы), при необходимости добавляем искусственные переменные.
        Если искусственные были добавлены - цель фазы I: сумма искусственных -> min.
        Строим симплекс-таблицу.
        """
        self.bas = [-1] * self.restriction_number
        used_cols = set()

        for i in range(self.restriction_number):
            for j in range(self.var_number):
                if (j not in used_cols and self.is_zero(self.a[i][j] - 1) and
                        all(self.is_zero(self.a[k][j]) for k in range(self.restriction_number) if k != i)):
                    used_cols.add(j)
                    self.bas[i] = j
                    break

        if -1 in self.bas:
            self.m = 1e12
            self.canonic_w = self.w[:]
            self.w = [0] * self.var_number + [self.m] * self.restriction_number
            for i in range(self.restriction_number):
                for j in range(self.restriction_number):
                    self.a[i].append(1 if i == j else 0)
            self.bas = [i for i in range(self.var_number, self.var_number + self.restriction_number)]
            self.var_number += self.restriction_number
            self.non_negative_variables += [True] * self.restriction_number

        self.build_table()

    def _repair_basis_row(self, m: list[list[float]], i: int, forbid_cols: set[int] | None = None) -> bool:
        """
        Ремонтирует базис в строке i так, чтобы получить допустимый (+1) базисный столбец и b_i >= 0.
        Предпочитает опорный элемент a_{ij} > 0. Если таких нет, но b_i = 0, — разрешает любой ненулевой.
        :param m: Результат build_table (составленная матрица (A|b)).
        :param i: Номер строки.
        :param forbid_cols: Столбцы, которые запрещено брать (например, искусственные на фазе II).
        :return: Возвращает True, если удалось подобрать столбец и привести его к единичному; False - если не вышло.
        """
        if forbid_cols is None:
            forbid_cols = set()

        b_i = m[i][-1]

        pos = [j for j in range(self.var_number) if j not in self.bas and j not in forbid_cols and m[i][j] > self.eps]
        if pos:
            j = max(pos, key=lambda jj: m[i][jj])
            piv = m[i][j]
            inv = 1.0 / piv
            m[i] = [x * inv for x in m[i]]
            for r in range(self.restriction_number):
                if r == i:
                    continue
                fac = m[r][j]
                if not self.is_zero(fac):
                    m[r] = [m[r][c] - fac * m[i][c] for c in range(self.var_number + 1)]
            self.bas[i] = j
            return True

        if self.is_zero(b_i):
            any_j = [j for j in range(self.var_number) if j not in self.bas and j not in forbid_cols and
                     not self.is_zero(m[i][j])]
            if any_j:
                j = max(any_j, key=lambda jj: abs(m[i][jj]))
                piv = m[i][j]
                inv = 1.0 / piv
                m[i] = [x * inv for x in m[i]]
                for r in range(self.restriction_number):
                    if r == i:
                        continue
                    fac = m[r][j]
                    if not self.is_zero(fac):
                        m[r] = [m[r][c] - fac * m[i][c] for c in range(self.var_number + 1)]
                self.bas[i] = j
                return True

        return False

    def _ensure_basis_identity(self, m: list[list[float]], forbid_cols: set[int] | None = None) -> None:
        """
        Делает базисные столбцы строго единичными (ровно +1 в своей строке, 0 в остальных) на матрице [A|b] in-place.
        Если столбец вырожден/нулевой - ОБЯЗАТЕЛЬНО пытается заменить базис в этой строке (_repair_basis_row).
        :param m: Результат build_table (составленная матрица (A|b)).
        :param forbid_cols: Столбцы, которые запрещено брать (например, искусственные на фазе II).
        """
        if forbid_cols is None:
            forbid_cols = set()

        for i in range(self.restriction_number):
            j = self.bas[i] if i < len(self.bas) else -1

            if j is None or j < 0 or j >= self.var_number:
                ok = self._repair_basis_row(m, i, forbid_cols)
                if not ok:
                    continue
                j = self.bas[i]

            pivot_row = i if not self.is_zero(m[i][j]) else None
            if pivot_row is None:
                for r in range(i + 1, self.restriction_number):
                    if not self.is_zero(m[r][j]):
                        pivot_row = r
                        break

            if pivot_row is None:
                ok = self._repair_basis_row(m, i, forbid_cols)
                if not ok:
                    continue
            else:
                if pivot_row != i:
                    m[i], m[pivot_row] = m[pivot_row], m[i]

                piv = m[i][j]
                inv = 1 / piv
                m[i] = [x * inv for x in m[i]]

                for r in range(self.restriction_number):
                    if r == i:
                        continue
                    fac = m[r][j]
                    if not self.is_zero(fac):
                        m[r] = [m[r][c] - fac * m[i][c] for c in range(self.var_number + 1)]

    def build_table(self) -> None:
        """
        Симплекс-таблица:
        [0 | C1 ... Cn | 0] - верхняя строка C_j,
        [b̄_i | Ā_i1 ... Ā_in | D_i] (i=1..m) - тело (D_i будем заполнять при выборе строки),
        [Z | (Z1−C1) ... (Zn−Cn) | 0] - нижняя строка оценок.
        Здесь Ā = B^{-1}A, b̄ = B^{-1}b; Z_j = Σ c_Bi * Ā_ij, Z = Σ c_Bi * b̄_i; внизу пишем Z_j − C_j.
        """
        # [A | b]
        m = [self.a[i][:] + [self.b[i]] for i in range(self.restriction_number)]

        # Столбцы, запрещённые для добора базиса (например, искусственные на фазе II)
        forbid = set()
        if hasattr(self, 'm'):
            # Если работаем уже не на М-цели (фаза II), запретим искусственные столбцы:
            # это можно понять по self.w: если в ней нет штрафов self.m - то мы уже на фазе II.
            has_m = any(abs(self.w[j] - self.m) <= 1e-12 for j in range(self.restriction_number))
            if not has_m:
                forbid = {j for j in range(self.var_number) if hasattr(self, 'm') and abs(
                    getattr(self, 'm') - self.canonic_w[j] if j < len(self.canonic_w) else 0.0) <= 1e-12}
                if not forbid:
                    forbid = {j for j in range(self.var_number) if j < len(self.w) and abs(self.w[j] - self.m) <= 1e-12}

        # Приводим базис к единичным и ремонтируем при необходимости
        self._ensure_basis_identity(m, forbid_cols=forbid)

        # Верхняя строка C_j
        top = [0.0] + self.w[:] + [0.0]

        # Тело таблицы (b_i | A_i* | D_i)
        body = [[m[i][-1]] + m[i][:-1] + [0.0] for i in range(self.restriction_number)]

        # Нижняя строка: Z и Z_j − C_j
        c_b = [self.w[j] if (j is not None and 0 <= j < self.var_number) else 0 for j in self.bas]
        zj = [sum(c_b[i] * m[i][j] for i in range(self.restriction_number)) for j in range(self.var_number)]
        z = sum(c_b[i] * m[i][-1] for i in range(self.restriction_number))
        bottom = [z] + [zj[j] - self.w[j] for j in range(self.var_number)] + [0]

        self.t = [top] + body + [bottom]

    def choose_entering(self) -> int | None:
        """
        Выбор ведущего столбца по последней строке (Z_j − C_j), строго по книге:
        для max: выбираем САМЫЙ ОТРИЦАТЕЛЬНЫЙ элемент (оптимум, если все ≥ 0),
        для min: выбираем САМЫЙ ПОЛОЖИТЕЛЬНЫЙ (оптимум, если все ≤ 0).
        Возвращает индекс переменной (0..n-1) или None, если оптимум.
        :return: Возвращает индекс ведущей строки.
        """
        n = self.var_number
        evals = self.t[-1][1:1 + n]  # (Z_j − C_j)

        if self.problem_type == 'max':
            j_best, v_best = None, 0
            for j, v in enumerate(evals):
                if v < v_best - self.eps or (j_best is None and v < -self.eps):
                    j_best, v_best = j, v
            return j_best
        else:  # 'min'
            j_best, v_best = None, 0.0
            for j, v in enumerate(evals):
                if v > v_best + self.eps or (j_best is None and v > self.eps):
                    j_best, v_best = j, v
            return j_best

    def choose_leaving(self, entering: int) -> int | None:
        """
        Выбор ведущей строки (правило минимального отношения):
        D_i = b̄_i / ā_i_entering при ā_i_entering > 0 - берём минимальное положительное D_i.
        Заполняет столбец D_i для наглядности.
        :param entering: Входящий столбец.
        :return: Возвращает индекс строки ограничений (0..m-1) или None (если неограниченность).
        """
        m = self.restriction_number
        col = 1 + entering  # сдвиг на A0 в таблице
        best_theta, best_i = None, None

        for i in range(m):
            a_ie = self.t[1 + i][col]
            if a_ie > self.eps:
                theta = self.t[1 + i][0] / a_ie
                self.t[1 + i][-1] = theta  # D_i
                if (best_theta is None) or (theta < best_theta - self.eps):
                    best_theta, best_i = theta, i
            else:
                self.t[1 + i][-1] = 0.0  # нет отношения / не используется

        return best_i  # None => неограниченность

    def pivot(self, row: int, col: int) -> None:
        """
        Поворот - просто обновляем базис: self.bas[row] = col.
        Непосредственные Жордан-преобразования делаются при следующем build_table(), где мы приводим B к I_m.
        :param row: Ведущая строка.
        :param col: Ведущий столбец.
        """
        self.bas[row] = col

    def simplex(self) -> bool:
        """
        Основной цикл симплекса (фаза I или II): критерий, выбор столбца/строки, шаг, повтор.
        :return: True - оптимум достигнут, False - целевая функция неограниченна.
        """
        max_iter = 10000

        for _ in range(max_iter):
            self.build_table()
            j = self.choose_entering()
            if j is None:
                return True  # критерий оптимальности выполнен
            i = self.choose_leaving(j)
            if i is None:
                return False  # признак неограниченности
            self.pivot(i, j)

        return True  # на всякий случай

    def from_auxiliary_to_current(self) -> None:
        """
        Переход с фазы I к фазе II:
        1) Выталкиваем искусственные из базиса (поворотами по неискусственным столбцам), сохраняя допустимость.
        2) Удаляем искусственные столбцы.
        3) Восстанавливаем исходную цель.
        4) Переиндексируем bas и добираем базис (строго +1-столбцы), строим таблицу фазы II.
        """

        # Определим индексы искусственных столбцов: по штрафам М в текущей цели
        if not hasattr(self, 'm'):
            self.build_table()
            return
        art = [j for j in range(self.var_number) if j < len(self.w) and abs(self.w[j] - self.m) <= 1e-12]
        if not art:
            self.build_table()
            return
        art_set = set(art)

        # Построим текущую [A|b] и приведём к B^{-1}A, B^{-1}b
        m = [self.a[i][:] + [self.b[i]] for i in range(self.restriction_number)]
        self._ensure_basis_identity(m)

        # Выталкиваем из базиса: стараемся заменить каждый искусственный j на неискусственный k
        for i in range(self.restriction_number):
            if self.bas[i] in art_set:
                b_i = m[i][-1]
                # приоритет: k с положительным коэффициент в строке i
                pos = [k for k in range(self.var_number) if k not in art_set and m[i][k] > self.eps]
                if pos:
                    k = max(pos, key=lambda kk: m[i][kk])
                else:
                    any_k = [k for k in range(self.var_number) if k not in art_set and not self.is_zero(m[i][k])]
                    if self.is_zero(b_i) and any_k:
                        k = max(any_k, key=lambda kk: abs(m[i][kk]))
                    else:
                        # оставить как есть — если b_i≈0, этот базис тоже допустим; удалим столбец далее
                        continue
                # pivot по (i,k)
                piv = m[i][k]
                inv = 1.0 / piv
                m[i] = [x * inv for x in m[i]]
                for r in range(self.restriction_number):
                    if r == i:
                        continue
                    fac = m[r][k]
                    if not self.is_zero(fac):
                        m[r] = [m[r][c] - fac * m[i][c] for c in range(self.var_number + 1)]
                self.bas[i] = k

        # Удаляем искусственные столбцы
        keep = [j for j in range(self.var_number) if j not in art_set]
        index_map = {old: new for new, old in enumerate(keep)}

        self.a = [[row[j] for j in keep] for row in self.a]
        self.non_negative_variables = [self.non_negative_variables[j] for j in keep]
        self.var_number = len(keep)

        # Восстанавливаем исходную цель фазы II
        if hasattr(self, 'canonic_w') and self.canonic_w:
            self.w = self.canonic_w[:self.var_number]
        else:
            self.w = [self.w[j] for j in keep]

        new_bas = [-1] * self.restriction_number
        used = set()
        for i in range(self.restriction_number):
            old = self.bas[i]
            if old in index_map:
                new_bas[i] = index_map[old]
                used.add(new_bas[i])
        self.bas = new_bas

        # Добор/ремонт базиса строго по +1-столбцам и сборка таблицы фазы II
        m2 = [self.a[i][:] + [self.b[i]] for i in range(self.restriction_number)]
        self._ensure_basis_identity(m2)
        self.build_table()

    def solve(self) -> str:
        """
        Решение исходной ЗЛП: проверка входа, канонизация, фаза I (М-метод),
        переход к фазе II, симплекс и вывод ответа. Табличная форма — как в книге.
        """
        errors = []

        if self.problem_type not in ['max', 'min']:
            errors.append('Значение "problem_type" может быть только "max" или "min".')
        if ((self.w == []) or (self.a == []) or (self.b == []) or (self.signs == []) or
                (self.non_negative_variables == [])):
            errors.append('Списки не могут быть пустыми.')
        if not all(isinstance(i, (int, float)) for i in self.w):
            errors.append('Список "w" должен содержать только числа (целые или дробные).')
        if not all(all(isinstance(i, (int, float)) for i in j) for j in self.a):
            errors.append('Все списки в "a" должны содержать только числа (целые или дробные).')
        if not all(isinstance(i, (int, float)) for i in self.b):
            errors.append('Список "b" должен содержать только числа (целые или дробные).')
        if not all(i in ['<=', '=', '>='] for i in self.signs):
            errors.append('Список "signs" может содержать только знаки сравнения ("<=", "=", ">=").')
        if not all(isinstance(i, bool) for i in self.non_negative_variables):
            errors.append('Список "non_negative_variables" должен содержать только булевы значения (true или false).')
        if not isinstance(self.eps, float):
            errors.append('Переменная "epsilon" может быть только дробным числом.')
        elif self.eps >= 1e-3:
            errors.append('Переменная "epsilon" может быть числом, меньшим 0.001.')
        if not (len(self.a) == len(self.b) == self.restriction_number):
            errors.append('Количество строк ограничений (длина "a") должно быть равно количеству знаков ограничений '
                          '("signs") и количеству правых частей ограничений ("b").')
        if not (self.var_number == len(self.w) == max([len(i) for i in self.a]) == min([len(i) for i in self.a])):
            errors.append('Количество заданных переменных в "non_negative_variables" должно быть равно количеству '
                          'переменных в каждом ограничении (списки в "a") и целевой функции ("w").')

        if errors:
            return (f'{Fonts.RED}{Fonts.BOLD}Ошибка!{Fonts.END}{Fonts.RED} ' +
                    f'{Fonts.BOLD}\nОшибка!{Fonts.END}{Fonts.RED} '.join(errors) + Fonts.END)

        s = f'ЗЛП на входе:\n' + return_zlp(
            self.problem_type, self.w, self.a, self.b, self.signs,
            self.non_negative_variables, self.negative_variables
        ) + '\n\n'

        self.zlp_to_canonical_form()
        s += 'Канонический вид ЗЛП:\n' + return_zlp(
            self.problem_type, self.w, self.a, self.b, self.signs,
            self.non_negative_variables, self.negative_variables
        ) + '\n\n'

        self.auxiliary_task_form()
        s += f'{Fonts.ITALIC}Базисные переменные: ' + ", ".join(
            [f'x{j + 1}' for j in sorted([b for b in self.bas if b is not None and b != -1])]
        ) + f'.{Fonts.END}\n'

        # будем считать, что мы в фазе I, если в self.w присутствуют штрафы m
        if hasattr(self, 'm') and any(abs(coef - self.m) <= 1e-12 for coef in self.w):
            s += 'Вспомогательная задача:\n' + return_zlp(
                self.problem_type, self.w, self.a, self.b, self.signs,
                self.non_negative_variables, self.negative_variables
            ) + '\n\n'

            # Симплекс на фазе I
            if not self.simplex():
                return s + (f'{Fonts.RED}Вспомогательная задача имеет неограниченное решение '
                            f'(убывает без нижней границы при допустимых x). '
                            f'Целевая функция ЗЛП неограниченна.{Fonts.END}')

            # Z - это первая ячейка нижней строки
            z_phase_1 = self.t[-1][0]

            # Проверка допустимости: все базисные искусственные должны быть = 0
            # распознаём искусственные по штрафу self.m
            n = self.var_number
            art_set = {j for j in range(n) if abs(self.w[j] - self.m) <= 1e-12}
            infeasible = False
            for i in range(self.restriction_number):
                j = self.bas[i]
                if j in art_set:
                    b_bar_i = self.t[1 + i][0]  # первый столбец тела — b̄_i
                    if b_bar_i > self.eps:
                        infeasible = True
                        break

            if infeasible or z_phase_1 > self.eps:
                return s + (f'{Fonts.RED}Вспомогательная задача не имеет решений (пуста). '
                            f'Минимум целевой функции вспомогательной задачи: {z_phase_1:.3f}.{Fonts.END}')

            # 2c) Переходим к фазе II: выталкиваем искусственные, удаляем их, возвращаем исходные C_j
            self.from_auxiliary_to_current()
        else:
            s += 'Вспомогательная задача не нужна.\n\n'

        # 3) Фаза II — обычный симплекс для исходной цели (после канонизации)
        if not self.simplex():
            return s + (f'{Fonts.RED}Целевая функция ЗЛП неограниченна '
                        f'(убывает без нижней границы при допустимых x).{Fonts.END}')

        # 4) Восстановление решения (значения базисных переменных — это b̄_i в строках)
        x_vals = ['0'] * self.var_number
        for i in range(self.restriction_number):
            bi = self.t[1 + i][0]
            j = self.bas[i]
            if j is not None and 0 <= j < self.var_number:
                x_vals[j] = '0' if abs(bi) <= self.eps else f'{bi:.3f}'

        # Каноническая и исходная цель
        w_canon = self.t[-1][0]
        flipped = getattr(self, 'was_max', None)
        if flipped is None:
            flipped = getattr(self, '_flipped_max_to_min', False)
        w_original = -w_canon if flipped else w_canon

        return s + (
            f'{Fonts.GREEN}Найдено решение ЗЛП в канонической форме: '
            f'x = ({" ".join(x_vals)}), '
            f'W_canon(x) = {w_canon:.3f}. '
            f'Для исходной цели: W(x) = {w_original:.3f}.{Fonts.END}'
        )


if __name__ == '__main__':
    print(ZLPSolver('problem.json').solve())
