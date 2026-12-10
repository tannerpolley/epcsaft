#!/usr/bin/env python3
import contextlib
import importlib.machinery
import importlib.util
import io
import shlex
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


SCRIPT = Path(__file__).resolve().parents[1] / 'check-pr-native'
SPEC = importlib.util.spec_from_loader('check_pr_native', importlib.machinery.SourceFileLoader('check_pr_native', str(SCRIPT)))
NATIVE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(NATIVE)


class LintCache(unittest.TestCase):
    def setUp(self):
        self.scratch = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.cache_path = self.scratch / 'cache'
        self.results = self.scratch / 'results'
        self.results.mkdir()
        self.changed = {'engine/meson.build'}
        self.versions = {name: '18.1.3' for name in ('clang-18', 'clang++-18', 'clang-tidy-18')}
        self.make_tree('gate-one')
        self.run_tidy = self.enterContext(patch.object(NATIVE, 'run'))
        self.enterContext(patch.object(NATIVE, 'output', side_effect=self.output))

    def make_tree(self, name):
        self.source = self.scratch / name / 'source'
        self.build = self.scratch / name / 'meson'
        self.build.mkdir(parents=True)
        native = self.source / 'engine/native'
        native.mkdir(parents=True)
        self.config = self.source / 'engine/.clang-tidy'
        self.nested_config = native / '.clang-tidy'
        self.config.write_text('Checks: clang-analyzer-*\n')
        self.nested_config.write_text('InheritParentConfig: true\n')
        self.header = native / 'transitive.hpp'
        self.header.write_text('#define VALUE 1\n')
        self.direct = native / 'direct.hpp'
        self.direct.write_text('#include "transitive.hpp"\n')
        self.first, self.second = native / 'a.cpp', native / 'b.cpp'
        self.first.write_text('#include "direct.hpp"\nint a = VALUE;\n')
        self.second.write_text('int b = 1;\n')
        self.units = {'a.o': self.first, 'b.o': self.second}
        self.commands = []
        for obj, unit in self.units.items():
            arguments = ['ccache', 'clang++-18', '-MD', '-Wall', '-DTEST=1', '-I' + str(native), '-I../venv/include',
                         '-o', obj, '-c', str(unit)]
            entry = {'file': str(unit), 'directory': str(self.build), 'output': obj}
            entry['command' if obj == 'a.o' else 'arguments'] = shlex.join(arguments) if obj == 'a.o' else arguments
            self.commands.append(entry)

    def output(self, name, *args, **kwargs):
        if args == ('--version',):
            return self.versions[name]
        if name != 'git':
            raise AssertionError((name, args))
        if args[0] == 'diff':
            return '\n'.join(sorted(self.changed))
        if '--others' in args:
            return ''
        return '\n'.join(str(path.relative_to(self.source)) for path in
                         (self.first, self.second, self.header, self.direct, self.config, self.nested_config))

    def dependencies(self):
        return (f'a.o: #deps 3, deps mtime 100 (VALID)\n    {self.first}\n    {self.direct}\n    {self.header}\n\n'
                f'b.o: #deps 1, deps mtime 101 (VALID)\n    {self.second}\n')

    def lint(self, *, full=False, dependencies=None):
        self.run_tidy.reset_mock()
        with io.StringIO() as log, contextlib.redirect_stdout(log):
            NATIVE.lint(log, self.build, self.source, self.results, 'base', full, 2, self.units, self.commands,
                        self.dependencies() if dependencies is None else dependencies,
                        {'head': 'head', 'tools': 'binary-content'}, [],
                        {'XDG_CACHE_HOME': str(self.scratch / 'xdg'), 'EPCSAFT_CLANG_TIDY_CACHE': str(self.cache_path)})
            self.summary = log.getvalue()

    def assert_linted(self, *, ran, hit):
        for kind, paths in [('run', ran), ('cached', hit), ('selection', ran + hit)]:
            self.assertEqual((self.results / f'lint-{kind}.txt').read_text().splitlines(), sorted(map(str, paths)))
        self.assertIn(f'clang-tidy cache: {len(hit)} hits, {len(ran)} misses (running {len(ran)} units)', self.summary)
        if ran:
            self.run_tidy.assert_called_once()
            args = self.run_tidy.call_args.args
            self.assertEqual(args[0], 'run-clang-tidy-18')
            self.assertEqual(len(args[8:]), len(ran))
            for pattern, path in zip(args[8:], sorted(ran), strict=True):
                self.assertRegex(str(path), pattern)
        else:
            self.run_tidy.assert_not_called()

    def test_cold_then_hit_with_missing_sweep_marker(self):
        self.changed.clear()
        self.lint()
        self.assert_linted(ran=[self.first, self.second], hit=[])
        for marker in (self.scratch / 'xdg/epcsaft/clang-tidy-swept').iterdir():
            marker.unlink()
        self.lint()
        self.assert_linted(ran=[], hit=[self.first, self.second])

    def test_build_input_sweep_reuses_identical_units_after_gate_relocation(self):
        self.lint()
        self.make_tree('gate-two')
        self.lint()
        self.assert_linted(ran=[], hit=[self.first, self.second])

    def test_source_and_transitive_header_each_invalidate_only_their_unit(self):
        self.lint()
        self.first.write_text(self.first.read_text() + 'int another = 1;\n')
        self.lint()
        self.assert_linted(ran=[self.first], hit=[self.second])
        self.header.write_text('#define VALUE 2\n')
        self.lint()
        self.assert_linted(ran=[self.first], hit=[self.second])

    def test_changed_header_selection_with_a_sweep_marker(self):
        self.lint()
        self.changed = {self.header.relative_to(self.source).as_posix()}
        self.header.write_text('#define VALUE 2\n')
        self.lint()
        self.assert_linted(ran=[self.first], hit=[])
        self.lint()
        self.assert_linted(ran=[], hit=[self.first])

    def test_parent_and_nested_config_changes_invalidate(self):
        self.lint()
        for config in (self.config, self.nested_config):
            with self.subTest(config=config):
                config.write_text(config.read_text() + 'WarningsAsErrors: "*"\n')
                self.lint()
                self.assert_linted(ran=[self.first, self.second], hit=[])

    def test_compile_flag_changes_invalidate(self):
        self.lint()
        self.commands[0]['command'] = self.commands[0]['command'].replace('-DTEST=1', '-DTEST=2')
        self.lint()
        self.assert_linted(ran=[self.first], hit=[self.second])
        self.commands[1]['arguments'].append('-Wextra')
        self.lint()
        self.assert_linted(ran=[self.second], hit=[self.first])

    def test_relocation_preserves_literal_macro_values(self):
        self.commands[0]['command'] += ' ' + shlex.quote('-DROOT="' + str(self.source) + '"')
        self.lint()
        self.make_tree('gate-two')
        self.commands[0]['command'] += ' ' + shlex.quote('-DROOT="' + str(self.source) + '"')
        self.lint()
        self.assert_linted(ran=[self.first], hit=[self.second])

    def test_user_headers_only_depfile_cannot_seed_a_result(self):
        self.commands[0]['command'] = self.commands[0]['command'].replace('-MD', '-MMD')
        self.lint()
        self.assert_linted(ran=[self.first, self.second], hit=[])
        self.lint()
        self.assert_linted(ran=[self.first], hit=[self.second])

    def test_compiler_and_tidy_versions_each_invalidate(self):
        self.lint()
        for tool in self.versions:
            with self.subTest(tool=tool):
                self.versions[tool] = '18.1.5'
                self.lint()
                self.assert_linted(ran=[self.first, self.second], hit=[])

    def test_missing_or_incomplete_evidence_never_reuses_or_seeds(self):
        self.lint()
        self.changed.clear()
        markers = set(self.cache_path.iterdir())
        dependencies = self.dependencies()
        for incomplete in (dependencies.split('\n\n')[1],
                           dependencies.replace(f'    {self.header}\n', ''),
                           dependencies.replace('(VALID)', '(STALE)', 1),
                           dependencies.replace(str(self.first), str(self.direct), 1),
                           dependencies.replace(str(self.header), str(self.header) + '.missing')):
            with self.subTest(dependencies=incomplete):
                self.lint(dependencies=incomplete)
                self.assert_linted(ran=[self.first], hit=[])
                self.assertEqual(set(self.cache_path.iterdir()), markers)

    def test_full_bypasses_passing_cache(self):
        self.lint()
        self.lint(full=True)
        self.assert_linted(ran=[self.first, self.second], hit=[])

    def test_failed_tidy_does_not_seed(self):
        self.run_tidy.side_effect = subprocess.CalledProcessError(1, 'run-clang-tidy-18')
        with self.assertRaises(subprocess.CalledProcessError):
            self.lint()
        self.assertEqual(list(self.cache_path.glob('*')), [])
        self.run_tidy.side_effect = None
        self.lint()
        self.assert_linted(ran=[self.first, self.second], hit=[])

    def test_all_compile_entries_for_a_source_must_pass(self):
        self.lint()
        first_entry = self.commands[0]
        variant = dict(first_entry, output='a-variant.o', command=first_entry['command'] + ' -DVARIANT')
        self.commands.append(variant)
        dependencies = self.dependencies().rstrip() + '\n\n' + self.dependencies().split('\n\n')[0].replace('a.o:', 'a-variant.o:')
        self.lint(dependencies=dependencies)
        self.assert_linted(ran=[self.first], hit=[self.second])
        self.lint(dependencies=dependencies)
        self.assert_linted(ran=[], hit=[self.first, self.second])

    def test_unproven_input_runs_even_with_an_unrelated_diff(self):
        self.lint()
        self.changed.clear()
        self.commands[0]['command'] = self.commands[0]['command'].replace('-DTEST=1', '-DTEST=2')
        self.lint()
        self.assert_linted(ran=[self.first], hit=[])

    def test_clang_tidy_extra_args_bypasses_cache(self):
        self.lint()
        self.changed.clear()
        extra = self.source / 'extra.hpp'
        for config in (
            f"Checks: '-*,bugprone-*'\nExtraArgs: ['-include', '{extra}']\n",
            f"Checks: '-*,bugprone-*'\n'ExtraArgs': ['-include', '{extra}']\n",
            f"{{Checks: '-*,bugprone-*', ExtraArgsBefore: ['-include', '{extra}']}}\n",
        ):
            with self.subTest(config=config):
                extra.write_text('#define EXTRA_OK 1\n')
                (self.source / '.clang-tidy').write_text(config)
                self.lint()
                self.assert_linted(ran=[self.first, self.second], hit=[])
                extra.write_text('#define EXTRA_OK (1 / 0)\n')
                self.lint()
                self.assert_linted(ran=[self.first, self.second], hit=[])


    def test_missing_pyyaml_bypasses_cache(self):
        self.lint()
        self.changed.clear()
        real_import = __import__

        def without_yaml(name, *args, **kwargs):
            if name == 'yaml':
                raise ImportError('no yaml')
            return real_import(name, *args, **kwargs)

        with unittest.mock.patch('builtins.__import__', side_effect=without_yaml):
            self.lint()
        self.assert_linted(ran=[self.first, self.second], hit=[])


if __name__ == '__main__':
    unittest.main()
