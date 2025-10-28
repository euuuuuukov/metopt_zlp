from json import load, dump
from random import choice, randint
from os import remove
from ZLPSolver import ZLPSolver
from fonts import Fonts


class DualZLPSolver:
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
        self.show_solution_process: bool = False
        self.eps: float = 0

        self.read_zlp()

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

    def solve(self) -> str:
        signs = [[]]
        signs_len = len(self.signs)
        w_len = len(self.w)
        if self.signs == ['<='] * signs_len:
            signs = ['>='] * w_len
        elif self.signs == ['>='] * signs_len:
            signs = ['<='] * w_len
        elif self.signs == ['='] * signs_len:
            signs = [choice(['<=', '>='])] * w_len

        if signs == [[]] and False not in self.non_negative_variables:
            return (f'{Fonts.RED}{Fonts.BOLD}Ошибка!{Fonts.END} {Fonts.RED}Для данной задачи не существует '
                    f'двойственной.{Fonts.END}')

        filename = ''.join(chr(randint(ord('a'), ord('z'))) for _ in range(10)) + '.json'
        with open(filename, 'w', encoding='utf-8') as file:
            dump({'problem_type': 'max' if self.problem_type == 'min' else 'min', 'w': self.b, 'a': [list(i) for i in zip(*self.a)], 'b': self.w,
                  'signs': signs, "non_negative_variables": [True] * signs_len, 'epsilon': self.eps}, file)

        s = f'{Fonts.BOLD}ИСХОДНАЯ ЗАДАЧА{Fonts.END}\n\n{ZLPSolver(self.zlp_filename).solve()}\n\n{Fonts.BOLD}'\
            f'ДВОЙСТВЕННАЯ ЗАДАЧА{Fonts.END}\n\n{ZLPSolver(filename).solve()}'

        remove(filename)

        return s


if __name__ == '__main__':
    print(DualZLPSolver('problem.json').solve())
