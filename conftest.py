import os
import sys

# делаем корень проекта импортируемым из тестов (import main, from data.generate ...)
ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
