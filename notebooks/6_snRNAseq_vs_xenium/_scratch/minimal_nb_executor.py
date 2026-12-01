"""
Minimal, dependency-free (no ipykernel/nbclient) notebook executor.
Runs each code cell via exec()/eval() in a shared namespace, captures stdout,
`display()` calls, the last bare expression's repr (mimicking Jupyter's
auto-display), and any new matplotlib figures created during the cell -- then
writes results back into the notebook's `outputs` fields so the .ipynb looks
like a normally-executed notebook.

We avoid nbclient/ipykernel here because kernel startup was failing under this
particular process's async/session environment (AssertionError in
nbclient's _async_cleanup_kernel after a kernel-manager start failure) even
though a bare jupyter_client KernelManager could start a kernel fine
interactively -- rather than debug that further, this sidesteps the whole
kernel machinery, which we don't need for a plain, non-interactive execution.
"""
import ast
import base64
import io
import json
import os
import sys
import traceback
import contextlib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

NB_PATH = os.path.abspath(sys.argv[1])

# Match real Jupyter behavior: cwd = the notebook's own directory (the notebook's
# `sys.path.append('../../src/pd_analysis')` import is relative to this).
os.chdir(os.path.dirname(NB_PATH))

nb = json.load(open(NB_PATH))
ns = {}

captured_displays = []


def custom_display(obj):
    try:
        text = obj.to_string() if hasattr(obj, 'to_string') else repr(obj)
    except Exception:
        text = repr(obj)
    captured_displays.append(text)


ns['display'] = custom_display

exec_count = 0
had_error = False

for cell in nb['cells']:
    if cell['cell_type'] != 'code':
        continue
    exec_count += 1
    source = ''.join(cell['source'])
    captured_displays.clear()
    pre_fignums = set(plt.get_fignums())
    outputs = []
    stdout_buf = io.StringIO()

    try:
        tree = ast.parse(source)
        last_expr = None
        if tree.body and isinstance(tree.body[-1], ast.Expr):
            last_expr = tree.body.pop()
        with contextlib.redirect_stdout(stdout_buf):
            exec(compile(tree, f'<cell {exec_count}>', 'exec'), ns)
            result = None
            if last_expr is not None:
                result = eval(compile(ast.Expression(last_expr.value), f'<cell {exec_count}>', 'eval'), ns)

        stdout_text = stdout_buf.getvalue()
        if stdout_text:
            outputs.append({'output_type': 'stream', 'name': 'stdout',
                             'text': stdout_text.splitlines(keepends=True)})

        for text in captured_displays:
            outputs.append({'output_type': 'display_data',
                             'data': {'text/plain': text.splitlines(keepends=True)},
                             'metadata': {}})

        if last_expr is not None and result is not None:
            outputs.append({'output_type': 'execute_result', 'execution_count': exec_count,
                             'data': {'text/plain': repr(result).splitlines(keepends=True)},
                             'metadata': {}})

        new_fignums = [n for n in plt.get_fignums() if n not in pre_fignums]
        for n in new_fignums:
            fig = plt.figure(n)
            buf = io.BytesIO()
            fig.savefig(buf, format='png', dpi=110, bbox_inches='tight')
            b64 = base64.b64encode(buf.getvalue()).decode('ascii')
            outputs.append({'output_type': 'display_data',
                             'data': {'image/png': b64, 'text/plain': ['<Figure>']},
                             'metadata': {}})
            plt.close(fig)

        cell['outputs'] = outputs
        cell['execution_count'] = exec_count
        print(f"[cell {exec_count}] OK", file=sys.stderr)

    except Exception:
        tb_lines = traceback.format_exc().splitlines()
        stdout_text = stdout_buf.getvalue()
        if stdout_text:
            outputs.append({'output_type': 'stream', 'name': 'stdout',
                             'text': stdout_text.splitlines(keepends=True)})
        outputs.append({'output_type': 'error', 'ename': 'Error', 'evalue': 'see traceback',
                         'traceback': tb_lines})
        cell['outputs'] = outputs
        cell['execution_count'] = exec_count
        print(f"[cell {exec_count}] FAILED:\n" + '\n'.join(tb_lines), file=sys.stderr)
        had_error = True
        break

json.dump(nb, open(NB_PATH, 'w'), indent=1)
print("wrote", NB_PATH, file=sys.stderr)
sys.exit(1 if had_error else 0)
