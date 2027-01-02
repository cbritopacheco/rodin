"""Provisioning failures must not become stale packages or skipped numerical work."""
import json
import os
import re
import shlex
import shutil
from pathlib import Path
import subprocess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import yaml

import ci_environment as environment


ROOT = Path(__file__).resolve().parents[1]


class EnvironmentTest(unittest.TestCase):
    def setUp(self):
        sleep = patch.object(environment.time, 'sleep')
        self.retry_sleep = sleep.start()
        self.addCleanup(sleep.stop)
        read_text = Path.read_text
        self.release = patch.object(Path, 'read_text', autospec=True,
                                   side_effect=lambda path, *args, **kwargs:
                                   'ID=ubuntu\nVERSION_ID="24.04"\nVERSION_CODENAME=noble\n' if str(path) == '/etc/os-release'
                                   else read_text(path, *args, **kwargs))
        self.release.start()
        self.addCleanup(self.release.stop)

    def test_reporting_disk_errors_warn_without_failing_successful_tests(self):
        workflow = yaml.safe_load((ROOT / '.github/workflows/TestGroup.yml').read_text())
        step = next(s for s in workflow['jobs']['Run']['steps']
                    if s.get('name') == 'Report execution disk usage')
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'build').mkdir()
            (root / 'rodin-apt-archives').mkdir()
            tools = root / 'bin'
            tools.mkdir()
            for name in ('df', 'du'):
                tool = tools / name
                tool.write_text('#!/bin/sh\necho "diagnostic: Permission denied" >&2\nexit 1\n')
                tool.chmod(0o755)
            result = subprocess.run(['bash', '-e', '-o', 'pipefail', '-c', step['run']],
                                    cwd=root, text=True, capture_output=True,
                                    env=dict(os.environ, PATH=str(tools) + os.pathsep + os.environ['PATH'],
                                             RUNNER_TEMP=str(root)))
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout.count('::warning::'), 3)
            self.assertIn('Permission denied', result.stderr)

    def test_python_dependency_reuses_exact_importable_version(self):
        with patch.object(environment.subprocess, 'run', return_value=SimpleNamespace(returncode=0)) as run:
            environment.install_python()
        run.assert_called_once()
        self.assertIn(environment.YAML_VERSION, run.call_args.args[0][-1])

    def test_python_install_retries_metadata_errors_and_timeouts_without_cached_responses(self):
        for error in [subprocess.CalledProcessError(2, 'pip'), subprocess.TimeoutExpired('pip', 180)]:
            with self.subTest(error=type(error).__name__), \
                    patch.object(environment.subprocess, 'run', side_effect=[
                        SimpleNamespace(returncode=1), error, SimpleNamespace(returncode=0),
                        SimpleNamespace(returncode=0)]) as run, \
                    patch.object(environment.time, 'sleep') as sleep:
                environment.install_python()
                first, second = run.call_args_list[1:3]
                self.assertEqual(first.args, second.args)
                self.assertIn('--no-cache-dir', first.args[0])
                self.assertIn('PyYAML==' + environment.YAML_VERSION, first.args[0])
                self.assertTrue(first.kwargs['check'])
                self.assertEqual(first.kwargs['timeout'], environment.PYTHON_INSTALL_TIMEOUT)
                sleep.assert_called_once_with(environment.PYTHON_RETRY_DELAY)

    def test_python_install_permanent_failure_is_not_accepted(self):
        with patch.object(environment.subprocess, 'run', side_effect=[
                SimpleNamespace(returncode=1), *[
                    subprocess.CalledProcessError(2, 'pip')
                    for _ in range(environment.PYTHON_INSTALL_ATTEMPTS)]]) as run, \
                patch.object(environment.time, 'sleep'):
            with self.assertRaisesRegex(RuntimeError, 'Could not install and import PyYAML'):
                environment.install_python()
        self.assertEqual(run.call_count, 1 + environment.PYTHON_INSTALL_ATTEMPTS)

    def test_python_install_verifies_import_after_pip_succeeds(self):
        outcomes = [SimpleNamespace(returncode=1)]
        for _ in range(environment.PYTHON_INSTALL_ATTEMPTS):
            outcomes.extend([SimpleNamespace(returncode=0), subprocess.CalledProcessError(1, 'import yaml')])
        with patch.object(environment.subprocess, 'run', side_effect=outcomes), \
                patch.object(environment.time, 'sleep'):
            with self.assertRaisesRegex(RuntimeError, 'Could not install and import PyYAML'):
                environment.install_python()

    def test_package_input_is_canonical_and_rejects_shell_or_apt_options(self):
        self.assertEqual(environment.packages('libx-dev lcov libx-dev'), ['lcov', 'libx-dev'])
        self.assertEqual(environment.packages('libx:amd64=1:2.3-4~ubuntu1'),
                         ['libx:amd64=1:2.3-4~ubuntu1'])
        for value in ['', '-y lcov', 'lcov; true', '$(id)', 'foo==1', 'foo >= 1']:
            with self.subTest(value=value), self.assertRaises(ValueError):
                environment.packages(value)

    def test_matching_compilers_are_selected_explicitly_after_verification(self):
        with tempfile.TemporaryDirectory() as folder, patch.dict(os.environ, GITHUB_ENV=str(Path(folder) / 'environment')), \
                patch.object(environment.subprocess, 'check_output', side_effect=['14.2.0\n', '14.2.0\n']) as probe, \
                patch.object(environment.subprocess, 'run') as cmake:
            environment.select_compiler('gcc-14')
            self.assertEqual(Path(os.environ['GITHUB_ENV']).read_text(), 'CC=gcc-14\nCXX=g++-14\n')
            self.assertEqual([call.args[0][0] for call in probe.call_args_list], ['gcc-14', 'g++-14'])
            cmake.assert_called_once_with(['cmake', '--version'], check=True, timeout=30)

    def test_cmake_probe_retries_only_timeouts_before_exporting_compilers(self):
        with tempfile.TemporaryDirectory() as folder, \
                patch.dict(os.environ, GITHUB_ENV=str(Path(folder) / 'environment')), \
                patch.object(environment.subprocess, 'check_output', return_value='14.2.0\n'), \
                patch.object(environment.subprocess, 'run', side_effect=[
                    subprocess.TimeoutExpired(['cmake', '--version'], 30),
                    SimpleNamespace(returncode=0)]) as probe, \
                patch.object(environment.time, 'sleep') as sleep:
            environment.select_compiler('gcc-14')
            self.assertEqual(probe.call_count, 2)
            sleep.assert_called_once_with(2)
            self.assertEqual(Path(os.environ['GITHUB_ENV']).read_text(), 'CC=gcc-14\nCXX=g++-14\n')

    def test_cmake_probe_exhaustion_or_failed_exit_cannot_export_compilers(self):
        for error in (subprocess.TimeoutExpired(['cmake', '--version'], 30),
                      subprocess.CalledProcessError(1, ['cmake', '--version'])):
            with self.subTest(error=error), tempfile.TemporaryDirectory() as folder, \
                    patch.dict(os.environ, GITHUB_ENV=str(Path(folder) / 'environment')), \
                    patch.object(environment.subprocess, 'check_output', return_value='14.2.0\n'), \
                    patch.object(environment.subprocess, 'run', side_effect=error) as probe, \
                    patch.object(environment.time, 'sleep') as sleep:
                with self.assertRaises((RuntimeError, subprocess.CalledProcessError)):
                    environment.select_compiler('gcc-14')
                self.assertEqual(probe.call_count, 3 if isinstance(error, subprocess.TimeoutExpired) else 1)
                self.assertEqual(sleep.call_count, 2 if isinstance(error, subprocess.TimeoutExpired) else 0)
                self.assertFalse(Path(os.environ['GITHUB_ENV']).exists())

    def test_mismatched_or_missing_compilers_cannot_export_a_fallback(self):
        for versions in [['13.3.0', '13.3.0'], ['14.2.0', '14.3.0'], FileNotFoundError('g++-14')]:
            with self.subTest(versions=versions), tempfile.TemporaryDirectory() as folder, \
                    patch.dict(os.environ, GITHUB_ENV=str(Path(folder) / 'environment')), \
                    patch.object(environment.subprocess, 'check_output', side_effect=versions), \
                    patch.object(environment.subprocess, 'run'):
                with self.assertRaises((RuntimeError, FileNotFoundError)):
                    environment.select_compiler('gcc-14')
                self.assertFalse(Path(os.environ['GITHUB_ENV']).exists())

    def test_compiler_arguments_cannot_inject_environment_variables(self):
        with patch.object(environment.subprocess, 'check_output') as probe:
            for compiler in ['gcc', 'gcc-14\nCXX=clang', 'clang-19', 'gcc-14; true']:
                with self.subTest(compiler=compiler), self.assertRaises(ValueError):
                    environment.select_compiler(compiler)
            probe.assert_not_called()

    def test_each_shared_backend_requests_the_explicit_compiler_pair(self):
        document = yaml.safe_load((ROOT / '.github/actions/test-environment/action.yml').read_text())
        command = next(step['run'] for step in document['runs']['steps'] if step.get('id') == 'packages')
        for mode in ['native', 'mpi', 'petsc', 'complex', 'ranges_real', 'ranges_complex', 'optional', 'default', 'baseline']:
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as folder:
                output = Path(folder) / 'output'
                subprocess.run(['bash', '-e', '-c', command], check=True,
                               env=dict(os.environ, MODE=mode, COMPILER='gcc-14', GITHUB_OUTPUT=str(output)))
                requested = environment.packages(output.read_text().strip().split('=', 1)[1])
                self.assertIn('gcc-14', requested)
                self.assertIn('g++-14', requested)
                self.assertIn('lcov', requested)

    def test_shared_environments_resolve_zlib_instead_of_reusing_image_version(self):
        for action, cases in [
                ('test-environment', [dict(MODE=mode, COMPILER='gcc-14') for mode in
                 ['native', 'mpi', 'petsc', 'complex', 'ranges_real', 'ranges_complex', 'optional', 'default', 'baseline']]),
                ('benchmark-environment', [dict(CONFIGURATION=mode) for mode in ['local', 'distributed']])]:
            document = yaml.safe_load((ROOT / '.github/actions' / action / 'action.yml').read_text())
            command = next(step['run'] for step in document['runs']['steps'] if step.get('id') == 'packages')
            for case in cases:
                with self.subTest(action=action, case=case), tempfile.TemporaryDirectory() as folder:
                    output = Path(folder) / 'output'
                    subprocess.run(['bash', '-e', '-c', command], check=True,
                                   env=dict(os.environ, **case, GITHUB_OUTPUT=str(output)))
                    requested = environment.packages(output.read_text().strip().split('=', 1)[1])
                    self.assertIn('zlib1g', requested)

    def test_shared_linux_environments_do_not_download_another_compiler_action(self):
        for name in ['test-environment', 'benchmark-environment']:
            text = (ROOT / '.github/actions' / name / 'action.yml').read_text()
            self.assertNotIn('aminya/setup-cpp', text)
            document = yaml.safe_load(text)
            steps = document['runs']['steps']
            install = next(i for i, step in enumerate(steps) if step.get('uses') == './.github/actions/apt-bundle')
            select = next(i for i, step in enumerate(steps) if 'ci_environment.py compiler' in step.get('run', ''))
            self.assertLess(install, select)

    def test_ample_space_never_removes_tools_or_requires_hosted_runner(self):
        with patch.object(environment.shutil, 'disk_usage', return_value=SimpleNamespace(free=20 * environment.GIB)), \
                patch.object(environment.subprocess, 'run') as run, patch.dict(os.environ, {}, clear=True):
            environment.disk_space(Path.cwd())
            run.assert_not_called()

    def test_cleanup_stops_as_soon_as_headroom_is_sufficient(self):
        with patch.object(environment.shutil, 'disk_usage', side_effect=[
                SimpleNamespace(free=3 * environment.GIB), SimpleNamespace(free=9 * environment.GIB)]), \
                patch.object(environment.Path, 'exists', return_value=True), \
                patch.object(environment.subprocess, 'run') as run, \
                patch.dict(os.environ, GITHUB_ACTIONS='true', RUNNER_ENVIRONMENT='github-hosted'):
            environment.disk_space(Path.cwd())
            run.assert_called_once_with(['sudo', 'rm', '-rf', '--', environment.CLEANUP_PATHS[0]], check=True)

    def test_low_space_on_local_or_self_hosted_runner_cannot_remove_system_tools(self):
        for runner in ['', 'self-hosted']:
            with self.subTest(runner=runner), \
                    patch.object(environment.shutil, 'disk_usage', return_value=SimpleNamespace(free=0)), \
                    patch.object(environment.subprocess, 'run') as run, \
                    patch.dict(os.environ, GITHUB_ACTIONS='true', RUNNER_ENVIRONMENT=runner):
                with self.assertRaisesRegex(RuntimeError, 'restricted'):
                    environment.disk_space(Path.cwd())
                run.assert_not_called()

    def test_cleanup_cannot_silently_accept_insufficient_space(self):
        with patch.object(environment.shutil, 'disk_usage', return_value=SimpleNamespace(free=0)), \
                patch.object(environment.Path, 'exists', return_value=True), \
                patch.object(environment.subprocess, 'run') as run, \
                patch.dict(os.environ, GITHUB_ACTIONS='true', RUNNER_ENVIRONMENT='github-hosted'):
            with self.assertRaisesRegex(RuntimeError, 'after allowlisted'):
                environment.disk_space(Path.cwd())
            self.assertEqual(run.call_count, len(environment.CLEANUP_PATHS))
            self.assertFalse(any('clean' in c.args[0] for c in run.call_args_list))

    def test_shared_producers_and_consumers_select_the_same_package_bundle(self):
        for action in ['test-environment', 'benchmark-environment']:
            document = yaml.safe_load((ROOT / '.github/actions' / action / 'action.yml').read_text())
            install = next(step for step in document['runs']['steps']
                           if step.get('uses') == './.github/actions/apt-bundle')
            self.assertEqual(install['with']['packages'], '${{ steps.packages.outputs.packages }}')
            self.assertEqual(install['with']['publish'], '${{ inputs.publish }}')
        for workflow, publish in [('BenchmarkConfiguration.yml', 'true'),
                                  ('BenchmarkGroup.yml', None)]:
            doc = yaml.safe_load((ROOT / '.github/workflows' / workflow).read_text())
            environments = [s for job in doc['jobs'].values() for s in job.get('steps', [])
                            if s.get('uses') == './.github/actions/benchmark-environment']
            self.assertTrue(environments)
            for step in environments:
                self.assertEqual(step['with'].get('publish'), publish)

    def test_snapshot_sources_select_signed_archive_versions_over_runner_packages(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            system.mkdir()
            original = 'deb [signed-by=/keys/ubuntu.gpg] https://archive.ubuntu.com/ubuntu noble main\n'
            (system / 'sources.list').write_text(original)
            (system / 'preferences').write_text('# Existing host preferences\n')
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'):
                options = environment.sources(root / 'snapshot', None, system)
            self.assertIn('APT::Snapshot=' + environment.SHARED_APT_SNAPSHOT, options)
            preferences = root / 'snapshot/preferences'
            self.assertIn('Dir::Etc::preferences=' + str(preferences), options)
            self.assertIn('Pin: release o=Ubuntu\nPin-Priority: 1001', preferences.read_text())
            self.assertIn('# Existing host preferences', preferences.read_text())
            self.assertEqual((root / 'snapshot/sources.list').read_text(),
                             original.replace('[signed-by=/keys/ubuntu.gpg]',
                                              '[signed-by=/keys/ubuntu.gpg snapshot=no]').replace(
                                 'https://archive.ubuntu.com/ubuntu',
                                 'https://snapshot.ubuntu.com/ubuntu/' + environment.SHARED_APT_SNAPSHOT + '/'))
            self.assertEqual((system / 'sources.list').read_text(), original)
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='latest;invalid'):
                with self.assertRaisesRegex(ValueError, 'snapshot'):
                    environment.sources(root / 'invalid', None, system)

    def test_every_snapshot_mirror_uses_only_the_same_signed_snapshot(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            system.mkdir()
            original = ('deb [signed-by=/keys/ubuntu.gpg] '
                        'http://azure.archive.ubuntu.com/ubuntu noble main universe\n')
            (system / 'sources.list').write_text(original)
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'):
                for index, mirror in enumerate(environment.MIRRORS):
                    options = environment.sources(root / str(index), mirror, system)
                    copied = (root / str(index) / 'sources.list').read_text()
                    self.assertIn('https://snapshot.ubuntu.com/ubuntu/' +
                                  environment.SHARED_APT_SNAPSHOT + '/', copied)
                    self.assertNotIn('archive.ubuntu.com', copied)
                    self.assertNotIn('mirrors.edge.kernel.org', copied)
                    self.assertIn('APT::Snapshot=' + environment.SHARED_APT_SNAPSHOT, options)
                    self.assertIn('signed-by=/keys/ubuntu.gpg', (root / str(index) / 'sources.list').read_text())
            self.assertEqual((system / 'sources.list').read_text(), original)

    def test_snapshot_resolves_runner_mirror_lists_before_the_first_update(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            parts = system / 'sources.list.d'
            parts.mkdir(parents=True)
            ubuntu = root / 'ubuntu-mirrors'
            ubuntu.write_text('http://azure.archive.ubuntu.com/ubuntu/ priority:1\n'
                              'https://archive.ubuntu.com/ubuntu/ priority:2\n')
            vendor = root / 'vendor-mirrors'
            vendor.write_text('https://vendor.example/apt\n')
            original = ('Types: deb\nURIs: mirror+file:' + str(ubuntu) + '\n'
                        'Suites: noble noble-updates\nComponents: main universe\n'
                        'Signed-By: /keys/ubuntu.gpg\n')
            third_party = 'deb mirror+file:' + str(vendor) + ' stable main\n'
            (parts / 'ubuntu.sources').write_text(original)
            (parts / 'vendor.list').write_text(third_party)
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'):
                environment.sources(root / 'snapshot', None, system)
            self.assertEqual((root / 'snapshot/sources.list.d/ubuntu.sources').read_text(),
                             original.replace('mirror+file:' + str(ubuntu),
                                              'https://snapshot.ubuntu.com/ubuntu/' +
                                              environment.SHARED_APT_SNAPSHOT + '/').rstrip('\n') +
                             '\nSnapshot: no\n')
            self.assertEqual((root / 'snapshot/sources.list.d/vendor.list').read_text(), third_party)
            self.assertEqual((parts / 'ubuntu.sources').read_text(), original)

    def test_snapshot_sources_exclude_live_indexes_and_preserve_vendor_trust(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            parts = system / 'sources.list.d'
            parts.mkdir(parents=True)
            legacy = ('# Keep this comment\n'
                      'deb [arch=amd64 snapshot=yes signed-by=/keys/ubuntu.gpg] '
                      'https://archive.ubuntu.com/ubuntu noble main\n')
            vendor = ('Types: deb\nURIs: https://vendor.example/apt\n'
                      'Suites: stable\nComponents: main\nSigned-By: /keys/vendor.gpg\n')
            ubuntu = ('Types: deb deb-src\nURIs: https://archive.ubuntu.com/ubuntu\n'
                      ' https://security.ubuntu.com/ubuntu\nSuites: noble noble-security\n'
                      'Components: main universe\nSigned-By: /keys/ubuntu.gpg\nSnapshot: yes\n')
            (system / 'sources.list').write_text(legacy)
            (parts / 'mixed.sources').write_text(ubuntu + '\n' + vendor)
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'):
                environment.sources(root / 'copy', None, system)
            copied = (root / 'copy/sources.list').read_text()
            self.assertIn('snapshot=no', copied)
            self.assertIn('signed-by=/keys/ubuntu.gpg', copied)
            self.assertNotIn('archive.ubuntu.com', copied)
            content = (root / 'copy/sources.list.d/mixed.sources').read_text()
            self.assertIn('Snapshot: no', content)
            self.assertNotIn('Snapshot: yes', content)
            self.assertNotIn('security.ubuntu.com', content)
            self.assertTrue(content.endswith(vendor))
            self.assertEqual((parts / 'mixed.sources').read_text(), ubuntu + '\n' + vendor)
            self.assertEqual((system / 'sources.list').read_text(), legacy)

    @unittest.skipUnless(shutil.which('apt-get'), 'APT is required for offline URI routing validation')
    def test_real_apt_routes_snapshots_on_fresh_fallbacks(self):
        version = subprocess.check_output(['apt-get', '--version'], text=True).splitlines()[0]
        match = re.search(r'apt (\d+)\.(\d+)', version)
        if not match or tuple(map(int, match.groups())) < (2, 7):
            self.skipTest('APT 2.7 or newer with snapshot support is required')
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            system.mkdir()
            for extension, content in [
                    ('list', 'deb [arch=amd64 signed-by=/keys/ubuntu.gpg] '
                     'https://archive.ubuntu.com/ubuntu noble main universe\n'),
                    ('sources', 'Types: deb\nURIs: https://archive.ubuntu.com/ubuntu\n'
                     'Suites: noble\nComponents: main universe\nArchitectures: amd64\n'
                     'Signed-By: /keys/ubuntu.gpg\n')]:
                source = system / 'sources.list.d' / ('ubuntu.' + extension)
                source.parent.mkdir(exist_ok=True)
                source.write_text(content)
                for index, mirror in enumerate(environment.MIRRORS):
                    destination = root / (extension + str(index))
                    with patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'):
                        options = environment.sources(destination, mirror, system)
                    result = subprocess.run(['apt-get', *options, '-o', 'APT::Architecture=amd64',
                                             '-o', 'Dir::State::lists=' + str(destination / 'lists'),
                                             '--print-uris', 'update'], check=True, text=True,
                                            capture_output=True, timeout=30)
                    uris = [shlex.split(line)[0] for line in result.stdout.splitlines()
                            if line.startswith("'")]
                    self.assertTrue(uris, result.stdout)
                    self.assertTrue(all(uri.startswith('https://snapshot.ubuntu.com/ubuntu/' +
                                                       environment.SHARED_APT_SNAPSHOT + '/')
                                        for uri in uris), uris)
                source.unlink()

    def test_only_snapshot_installs_allow_exact_package_downgrades(self):
        for options, operation, expected in [([], 'install', False),
                (['-o', 'APT::Snapshot=' + environment.SHARED_APT_SNAPSHOT], 'install', True),
                (['-o', 'APT::Snapshot=' + environment.SHARED_APT_SNAPSHOT], 'update', False)]:
            with self.subTest(operation=operation, options=options), \
                    patch.object(environment.subprocess, 'run', return_value=SimpleNamespace(stdout='')) as run:
                environment.apt([operation], options, Path('/cache'), 90)
                command = run.call_args.args[0]
                self.assertEqual('--allow-downgrades' in command, expected)
                self.assertNotIn('--allow-unauthenticated', command)
                self.assertNotIn('Acquire::AllowInsecureRepositories=true', command)

    def test_mirror_copy_preserves_signatures_suites_components_and_third_party_sources(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); system = root / 'etc'; parts = system / 'sources.list.d'
            parts.mkdir(parents=True)
            deb822 = ('Types: deb\nURIs: http://azure.archive.ubuntu.com/ubuntu/\n'
                      'Suites: noble noble-updates\nComponents: main universe\n'
                      'Signed-By: /usr/share/keyrings/ubuntu-archive-keyring.gpg\n')
            (parts / 'ubuntu.sources').write_text(deb822)
            third_party = 'deb [signed-by=/keys/vendor.gpg] https://vendor.example/apt stable main\n'
            (parts / 'vendor.list').write_text(third_party)
            (system / 'sources.list').write_text('deb http://security.ubuntu.com/ubuntu noble-security main\n')
            original = {str(p): p.read_bytes() for p in system.rglob('*') if p.is_file()}
            destination = root / 'fallback'
            options = environment.sources(destination, environment.MIRRORS[1], system)
            self.assertIn('Dir::Etc::sourceparts=' + str(destination / 'sources.list.d'), options)
            self.assertEqual((destination / 'sources.list.d/ubuntu.sources').read_text(),
                             deb822.replace('http://azure.archive.ubuntu.com/ubuntu/',
                                            'https://archive.ubuntu.com/ubuntu/'))
            self.assertEqual((destination / 'sources.list.d/vendor.list').read_text(), third_party)
            self.assertIn('noble-security main', (destination / 'sources.list').read_text())
            self.assertEqual(original, {str(p): p.read_bytes() for p in system.rglob('*') if p.is_file()})

    def test_apt_bounds_entire_privileged_process_group_without_weakening_validation(self):
        with patch.object(environment.subprocess, 'run', return_value=SimpleNamespace(stdout='ok')) as run:
            self.assertEqual(environment.apt(['update'], ['-o', 'source=copy'], Path('/cache'), 90, capture=True), 'ok')
        command = run.call_args.args[0]
        self.assertEqual(command[:10], ['sudo', 'env', 'DEBIAN_FRONTEND=noninteractive', 'LC_ALL=C',
                                       'timeout', '--signal=TERM', '--kill-after=5', '90', 'apt-get', '-o'])
        for option in ['Acquire::Retries=1', 'Acquire::https::Timeout=20',
                       'APT::Update::Error-Mode=any', 'APT::Keep-Downloaded-Packages=true',
                       'Acquire::Languages=none', 'Acquire::IndexTargets::deb::CNF::DefaultEnabled=false',
                       'Dir::Cache::archives=/cache']:
            self.assertIn(option, command)
        self.assertTrue(run.call_args.kwargs['check'])
        self.assertFalse(any('AllowUnauthenticated' in x or 'allow-unauthenticated' in x for x in command))

    def test_fallback_resolves_ubuntu_mirror_file_indirection(self):
        for hosted in ('http://azure.archive.ubuntu.com/ubuntu/',
                       'http://us-east-2.ec2.archive.ubuntu.com/ubuntu/'):
            with self.subTest(hosted=hosted):
                self.check_fallback_resolves_ubuntu_mirror_file_indirection(hosted)

    def check_fallback_resolves_ubuntu_mirror_file_indirection(self, hosted):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); system = root / 'etc'; parts = system / 'sources.list.d'
            parts.mkdir(parents=True)
            mirror_list = root / 'apt-mirrors.txt'
            mirror_list.write_text(hosted + ' priority:1\n'
                                   'http://archive.ubuntu.com/ubuntu/ priority:2\n'
                                   'http://security.ubuntu.com/ubuntu/ priority:3\n')
            vendor_list = root / 'vendor-mirrors.txt'
            vendor_list.write_text('https://vendor.example/packages\n')
            original = ('Types: deb\nURIs: mirror+file:' + str(mirror_list) + '\n'
                        'Suites: noble noble-updates noble-security\nComponents: main universe\n'
                        'Signed-By: /usr/share/keyrings/ubuntu-archive-keyring.gpg\n')
            (parts / 'ubuntu.sources').write_text(original)
            vendor = 'deb mirror+file:' + str(vendor_list) + ' stable main\n'
            (parts / 'vendor.list').write_text(vendor)
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='', GITHUB_ACTIONS='true',
                            RUNNER_ENVIRONMENT='github-hosted'):
                for i, mirror in enumerate(environment.MIRRORS):
                    destination = root / ('attempt-' + str(i))
                    environment.sources(destination, mirror, system)
                    text = (destination / 'sources.list.d/ubuntu.sources').read_text()
                    self.assertEqual(text, original if mirror is None else original.replace(
                        'mirror+file:' + str(mirror_list), mirror + '/'))
                    self.assertEqual((destination / 'sources.list.d/vendor.list').read_text(), vendor)
                    self.assertFalse((destination / 'sources.list.d/rodin-ubuntu.sources').exists())
            self.assertEqual((parts / 'ubuntu.sources').read_text(), original)

    def test_dependency_closure_excludes_virtual_edges_and_preserves_exact_requests(self):
        output = ('libhdf5-dev\n  Depends: libhdf5-103-1t64\nlibhdf5-103-1t64\n'
                  '  Depends: liblzma5\nliblzma5\nlibudev1:amd64\nzlib1g\n'
                  '<mpi-provider>\n  |Depends: unused-provider\n')
        options = ['-o', 'Dir::Etc::sourcelist=signed.list']
        with patch.object(environment.subprocess, 'check_output', return_value=output) as query:
            self.assertEqual(environment.installed_dependencies(
                ['libhdf5-dev', 'zlib1g=1.3'], options),
                ['libhdf5-103-1t64', 'liblzma5', 'libudev1:amd64'])
        command = query.call_args.args[0]
        self.assertEqual(command[:4], ['apt-cache', *options, 'depends'])
        self.assertIn('--installed', command)
        self.assertIn('--recurse', command)
        self.assertIn('--important', command)
        self.assertEqual(query.call_args.kwargs['timeout'], environment.INDEX_TIMEOUT)

    def test_satisfied_preinstalled_runtime_dependencies_are_explicitly_upgraded(self):
        dependencies = ['liblzma5', 'libudev1', 'zlib1g']
        versions = dict(lcov='2.0-1', liblzma5='5.6-1', libudev1='255-2', zlib1g='1.3-2')
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'installed_dependencies', return_value=dependencies), \
                patch.object(environment, 'candidates', side_effect=[
                    {'lcov': '2.0-1'}, {k: versions[k] for k in dependencies}]) as candidates, \
                patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                patch.object(environment, 'apt', side_effect=[None, '', '']) as apt:
            root = Path(tmp)
            plan = environment.prepare(['lcov'], root / 'cache', root / 'state')
        self.assertEqual([c.args[0] for c in candidates.call_args_list], [['lcov'], dependencies])
        self.assertEqual(plan['versions'], versions)
        self.assertEqual(apt.call_args_list[0].args[3], environment.INDEX_REFRESH_TIMEOUT)
        self.assertTrue(all(call.args[3] == environment.INDEX_TIMEOUT
                            for call in apt.call_args_list[1:]))
        simulation = apt.call_args_list[-1].args[0]
        for name, version in versions.items():
            self.assertIn(name + '=' + version, simulation)
        self.assertIn('--no-remove', simulation)

    def test_new_mpi_and_hwloc_packages_expose_preinstalled_udev_on_both_images(self):
        # Mirrors apt-cache --installed: an uninstalled target is not traversed,
        # but an explicitly supplied root is processed even before installation.
        plans = []
        for installed_udev in ['255-1', '255-2']:
            with self.subTest(installed_udev=installed_udev), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                queries = []
                simulations = []
                def query(command, **kwargs):
                    if command[:2] == ['dpkg', '--print-architecture']:
                        return 'amd64\n'
                    if 'depends' in command:
                        queries.append(command)
                        output = 'mpi-default-bin\n'
                        if 'libhwloc15=2.10-1' in command:
                            output += 'libhwloc15\n  Depends: libudev1\nlibudev1\n'
                        return output
                    self.assertIn('policy', command)
                    versions = {'mpi-default-bin': '1.15-1', 'libudev1': '255-2'}
                    names = command[command.index('policy') + 1:]
                    return ''.join(name + ':\n  Installed: ' +
                                   (installed_udev if name == 'libudev1' else '(none)') +
                                   '\n  Candidate: ' + versions[name] + '\n' for name in names)
                def apt(command, *args, **kwargs):
                    if command == ['update']:
                        return None
                    self.assertIn('--no-remove', command)
                    simulations.append(command)
                    output = ('Inst mpi-default-bin (1.15-1 Ubuntu [amd64])\n'
                              'Inst libopenmpi3t64 (4.1-1 Ubuntu [amd64])\n'
                              'Inst libhwloc15 (2.10-1 Ubuntu [amd64])\n')
                    if 'libudev1=255-2' in command and installed_udev != '255-2':
                        output += 'Inst libudev1 [255-1] (255-2 Ubuntu [amd64])\n'
                    return output
                with patch.object(environment, 'sources', return_value=[]), \
                        patch.object(environment.subprocess, 'check_output', side_effect=query), \
                        patch.object(environment, 'apt', side_effect=apt):
                    plan = environment.prepare(['mpi-default-bin'], root / 'cache', root / 'state')
                plans.append(plan['versions'])
                self.assertEqual(len(simulations), 2)
                self.assertNotIn('libudev1=255-2', simulations[0])
                self.assertIn('libudev1=255-2', simulations[1])
                self.assertTrue(any('libhwloc15=2.10-1' in command for command in queries))
                self.assertEqual(plan['versions']['libudev1'], '255-2')
        self.assertEqual(plans[0], plans[1])

    def test_dependency_expansion_reaches_a_fixed_point_without_losing_prior_pins(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'installed_dependencies', side_effect=[['runtime'], ['runtime', 'base'], []]), \
                patch.object(environment, 'candidates', side_effect=[
                    {'app': '1'}, {'runtime': '2'}, {'base': '3'}]), \
                patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                patch.object(environment, 'apt', side_effect=[None, '', '', '']) as apt:
            root = Path(tmp)
            plan = environment.prepare(['app'], root / 'cache', root / 'state')
        self.assertEqual(plan['versions'], {'app': '1', 'runtime': '2', 'base': '3'})
        self.assertTrue(set(apt.call_args_list[1].args[0]) <= set(apt.call_args_list[2].args[0]))
        self.assertTrue(set(apt.call_args_list[2].args[0]) <= set(apt.call_args_list[3].args[0]))

    def test_systemd_package_inventory_includes_installed_binaries_and_architecture(self):
        inventory = ('installed\tsystemd\tlibudev1\tamd64\n'
                     'installed\tsystemd\tlibudev1\ti386\n'
                     'installed\tsystemd\tsystemd-sysv\tamd64\n'
                     'config-files\tsystemd\tsystemd-resolved\tamd64\n'
                     'installed\tinit-system-helpers\tinit\tall\n')
        with patch.object(environment.subprocess, 'check_output', return_value=inventory):
            self.assertEqual(environment.installed_systemd_packages('amd64'),
                             {'libudev1', 'libudev1:i386', 'systemd-sysv'})

    def test_bundle_plan_pins_installed_systemd_reverse_dependencies(self):
        version = '255.4-1ubuntu8.18'
        siblings = {'libsystemd0', 'libudev1', 'systemd', 'systemd-sysv', 'udev'}
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'installed_systemd_packages', return_value=siblings), \
                patch.object(environment, 'installed_dependencies', return_value=[]), \
                patch.object(environment, 'candidates', side_effect=lambda names, _: {
                    name: version if name.split(':')[0] in siblings else '1' for name in names}) as resolve, \
                patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                patch.object(environment, 'apt', side_effect=[None,
                    f'Inst libudev1:amd64 ({version} Ubuntu [amd64])\n', '']) as apt:
            root = Path(tmp)
            plan = environment.prepare(['app'], root / 'cache', root / 'state', for_bundle=True)

        self.assertEqual(resolve.call_args.args[0], sorted(siblings - {'libudev1'}))
        self.assertEqual(set(plan['versions']), {'app', 'libudev1:amd64'} | (siblings - {'libudev1'}))
        self.assertEqual(plan['versions']['systemd-sysv'], version)
        self.assertIn(f'systemd-sysv={version}', apt.call_args.args[0])
        self.assertIn('--no-remove', apt.call_args.args[0])

    def test_live_conflict_revalidates_requested_and_solver_pins(self):
        conflict = subprocess.CalledProcessError(100, 'apt-get', output='unmet dependencies')
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'installed_dependencies', return_value=['runtime']), \
                patch.object(environment, 'candidates', side_effect=[{'app': '1'}, {'runtime': '3'}]), \
                patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                patch.object(environment, 'apt', side_effect=[
                    None, 'Inst lib (2 Ubuntu [amd64])\n', conflict, '']) as apt:
            root = Path(tmp)
            plan = environment.prepare(['app=1'], root / 'cache', root / 'state')
        self.assertEqual(plan['versions'], {'app': '1', 'lib': '2'})
        self.assertIn('runtime=3', apt.call_args_list[2].args[0])
        self.assertEqual(apt.call_args.args[0],
                         ['--simulate', '--no-remove', 'install', 'app=1', 'lib=2'])

    def test_bundle_and_snapshot_conflicts_never_relax_the_plan(self):
        for bundle, options in [(True, []), (False, ['-o', 'APT::Snapshot=20261201T000000Z'])]:
            with self.subTest(bundle=bundle), tempfile.TemporaryDirectory() as tmp, \
                    patch.object(environment, 'sources', return_value=options), \
                    patch.object(environment, 'installed_systemd_packages', return_value=set()), \
                    patch.object(environment, 'installed_dependencies', return_value=['runtime']), \
                    patch.object(environment, 'candidates', side_effect=[{'app': '1'}, {'runtime': '3'}]), \
                    patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                    patch.object(environment, 'apt', side_effect=[
                        None, '', subprocess.CalledProcessError(100, 'apt-get')]):
                root = Path(tmp)
                with self.assertRaises(subprocess.CalledProcessError):
                    environment.prepare(['app'], root / 'cache', root / 'state', for_bundle=bundle)
                self.assertFalse((root / 'state/plan.json').exists())

    def test_conflicting_solver_versions_fail_before_plan_is_saved(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'candidates', return_value={'app': '1'}), \
                patch.object(environment, 'apt', side_effect=[None, 'Inst app (2 Ubuntu [amd64])\n']):
            root = Path(tmp)
            with self.assertRaisesRegex(ValueError, 'Conflicting resolved version'):
                environment.prepare(['app=1'], root / 'cache', root / 'state')
            self.assertFalse((root / 'state/plan.json').exists())

    def test_all_dedicated_consumers_use_the_shared_producer_environment(self):
        jobs = yaml.safe_load((ROOT / '.github/ci/targeted-lanes.yml').read_text())['jobs']
        for name, job in jobs.items():
            with self.subTest(job=name):
                restore = [s for s in job['steps'] if s.get('uses') == './.github/actions/test-build']
                self.assertEqual(len(restore), 1)
                self.assertEqual(restore[0]['with']['environment'], 'true')
                self.assertFalse(any(s.get('uses') in [
                    'aminya/setup-cpp@v1', './.github/actions/apt-dependencies'] for s in job['steps']))

    def test_prepare_pins_transitive_versions_and_cache_key_changes_with_plan(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'installed_dependencies', return_value=[]), \
                patch.object(environment, 'candidates', side_effect=[{'lcov': '2.0-1'}, {'lcov': '2.0-1'}]), \
                patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                patch.object(environment, 'apt', side_effect=[None, 'Inst libdep (3.1-2 Ubuntu [amd64])\n',
                                                             'Inst libdep (3.1-2 Ubuntu [amd64])\n',
                                                             None, 'Inst libdep (3.1-3 Ubuntu [amd64])\n',
                                                             'Inst libdep (3.1-3 Ubuntu [amd64])\n']):
            root = Path(tmp); output = root / 'output'
            with patch.dict(os.environ, GITHUB_OUTPUT=str(output), ImageOS='ubuntu24', ImageVersion='same'):
                plan = environment.prepare(['lcov'], root / 'cache', root / 'state')
                environment.prepare(['lcov'], root / 'cache', root / 'state')
            self.assertEqual(plan['versions'], {'lcov': '2.0-1', 'libdep': '3.1-2'})
            keys = [x for x in output.read_text().splitlines() if x.startswith('key=')]
            prefixes = [x for x in output.read_text().splitlines() if x.startswith('restore-prefix=')]
            self.assertNotEqual(keys[0], keys[1])
            self.assertEqual(prefixes[0], prefixes[1])

    def test_empty_or_disabled_ubuntu_sources_get_a_signed_snapshot_fallback(self):
        for disabled in [False, True]:
            with self.subTest(disabled=disabled), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                system = root / 'etc'
                parts = system / 'sources.list.d'
                parts.mkdir(parents=True)
                vendor = 'deb [signed-by=/keys/vendor.gpg] https://vendor.example/repo stable main\n'
                (parts / 'vendor.list').write_text(vendor)
                if disabled:
                    (parts / 'ubuntu.sources').write_text(
                        'Types: deb\nURIs: https://archive.ubuntu.com/ubuntu\n'
                        'Suites: noble\nComponents: main\nEnabled: no\n')
                keyring = root / 'ubuntu.gpg'
                keyring.write_bytes(b'Ubuntu archive keyring fixture')
                with patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'), \
                        patch.object(environment, 'UBUNTU_KEYRING', keyring):
                    environment.sources(root / 'state', None, system)
                generated = (root / 'state/sources.list.d/rodin-ubuntu.sources').read_text()
                self.assertIn('URIs: https://snapshot.ubuntu.com/ubuntu/' +
                              environment.SHARED_APT_SNAPSHOT + '/', generated)
                self.assertIn('Suites: noble noble-updates noble-backports noble-security', generated)
                self.assertIn('Components: main restricted universe multiverse', generated)
                self.assertIn('Signed-By: ' + str(keyring), generated)
                self.assertNotIn('Trusted:', generated)
                self.assertEqual((root / 'state/sources.list.d/vendor.list').read_text(), vendor)
                self.assertEqual((parts / 'vendor.list').read_text(), vendor)

    def test_binary_index_target_is_required_even_if_the_runner_disables_it(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            system.mkdir()
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT=''):
                options = environment.sources(root / 'state', None, system)
            with patch.object(environment.subprocess, 'run') as run, \
                    patch.object(environment.subprocess, 'check_output', side_effect=[
                        'lcov:\n  Candidate: 2.0-1\n', '']) as query:
                environment.apt(['update'], options, Path('/cache'), 180)
                self.assertEqual(environment.candidates(['lcov'], options), {'lcov': '2.0-1'})
                self.assertEqual(environment.installed_dependencies(['lcov=2.0-1'], options), [])
            commands = [run.call_args.args[0], *(call.args[0] for call in query.call_args_list)]
            for command in commands:
                self.assertIn('Acquire::IndexTargets::deb::Packages::DefaultEnabled=true', command)
                self.assertNotIn('--allow-unauthenticated', command)
            self.assertIn('APT::Update::Error-Mode=any', commands[0])

    def test_hosted_live_apt_recovers_an_empty_binary_source_set(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            parts = system / 'sources.list.d'
            parts.mkdir(parents=True)
            keyring = root / 'ubuntu.gpg'
            keyring.touch()
            (parts / 'ubuntu.sources').write_text(
                'Types: deb\nURIs: https://archive.ubuntu.com/ubuntu\n'
                'Suites: noble\nComponents: main\nEnabled: no\n'
                '\nTypes: deb-src\nURIs: https://archive.ubuntu.com/ubuntu\n'
                'Suites: noble\nComponents: universe\nSigned-By: ' + str(keyring) + '\n')
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='', GITHUB_ACTIONS='true',
                            RUNNER_ENVIRONMENT='github-hosted'), \
                    patch.object(environment, 'UBUNTU_KEYRING', keyring):
                for i, mirror in enumerate(environment.MIRRORS):
                    destination = root / str(i)
                    options = environment.sources(destination, mirror, system)
                    generated = (destination / 'sources.list.d/rodin-ubuntu.sources').read_text()
                    archive = mirror or environment.MIRRORS[1]
                    self.assertIn('URIs: ' + archive + '/\n', generated)
                    self.assertIn('Components: main restricted universe multiverse', generated)
                    self.assertIn('Signed-By: ' + str(keyring), generated)
                    self.assertNotIn('Trusted:', generated)
                    self.assertFalse(any(option.startswith('APT::Snapshot=') for option in options))

    def test_snapshot_recovery_requires_the_existing_ubuntu_trust_root(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            system = root / 'etc'
            system.mkdir()
            with patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'), \
                    patch.object(environment, 'UBUNTU_KEYRING', root / 'missing.gpg'):
                with self.assertRaisesRegex(RuntimeError, 'Ubuntu archive keyring'):
                    environment.sources(root / 'state', None, system)
            self.assertFalse((root / 'state/sources.list.d/rodin-ubuntu.sources').exists())

    def test_missing_candidate_retries_refresh_before_pinning_any_plan(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'installed_dependencies', return_value=[]), \
                patch.object(environment, 'candidates', side_effect=[
                    environment.MissingCandidate('No APT candidate for lcov'), {'lcov': '2.0-1'}]), \
                patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                patch.object(environment, 'apt', side_effect=[None, None, '']) as apt:
            root = Path(directory)
            plan = environment.prepare(['lcov'], root / 'cache', root / 'state')
            self.assertEqual(plan['source_index'], 1)
            self.assertEqual(plan['versions'], {'lcov': '2.0-1'})
            self.assertEqual([call.args[0][0] for call in apt.call_args_list], ['update', 'update', '--simulate'])
            self.retry_sleep.assert_called_once()

    def test_missing_candidates_exhaust_without_saving_a_plan(self):
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'candidates', side_effect=environment.MissingCandidate('No APT candidate for lcov')), \
                patch.object(environment, 'apt') as apt:
            root = Path(directory)
            with self.assertRaisesRegex(RuntimeError, 'All signed APT index sources failed'):
                environment.prepare(['lcov'], root / 'cache', root / 'state')
            self.assertEqual(apt.call_count, 3)
            self.assertEqual(self.retry_sleep.call_count, 2)
            self.assertFalse((root / 'state/plan.json').exists())

    def test_signed_index_outage_has_bounded_backoff_and_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]) as sources, \
                patch.object(environment, 'candidates') as candidates, \
                patch.object(environment.random, 'uniform', return_value=7) as jitter, \
                patch.object(environment, 'apt', side_effect=subprocess.CalledProcessError(100, 'apt')) as apt:
            root = Path(tmp)
            with self.assertRaisesRegex(RuntimeError, 'All signed APT index sources failed'):
                environment.prepare(['lcov'], root / 'cache', root / 'state')
            self.assertFalse((root / 'state/plan.json').exists())
        self.assertEqual(apt.call_count, 3)
        self.assertTrue(all(call.args[0] == ['update'] for call in apt.call_args_list))
        self.assertEqual([call.args[0] for call in self.retry_sleep.call_args_list], [37, 127])
        self.assertEqual(jitter.call_count, 2)
        jitter.assert_called_with(0, environment.APT_RETRY_JITTER)
        candidates.assert_not_called()
        self.assertEqual([call.args[1] for call in sources.call_args_list], list(environment.MIRRORS))

    def test_index_failure_retries_another_signed_mirror(self):
        original = ['-o', 'Dir::Etc::sourcelist=original.list']
        fallback = ['-o', 'Dir::Etc::sourcelist=fallback.list']
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', side_effect=[original, fallback]), \
                patch.object(environment, 'installed_dependencies', return_value=[]), \
                patch.object(environment, 'candidates', return_value={'lcov': '2.0-1'}) as candidates, \
                patch.object(environment.subprocess, 'check_output', return_value='amd64\n'), \
                patch.object(environment, 'apt', side_effect=[subprocess.CalledProcessError(100, 'apt'), None, '']) as apt:
            root = Path(tmp)
            plan = environment.prepare(['lcov'], root / 'cache', root / 'state')
            self.assertEqual(plan['source_index'], 1)
            self.retry_sleep.assert_called_once()
            self.assertEqual([c.args[0][0] for c in apt.call_args_list], ['update', 'update', '--simulate'])
            candidates.assert_called_once_with(['lcov'], fallback)

    def test_candidate_policy_reads_the_selected_source_definitions(self):
        options = ['-o', 'Dir::Etc::sourcelist=fallback.list',
                   '-o', 'Dir::Etc::sourceparts=fallback.parts']
        with patch.object(environment.subprocess, 'check_output',
                          return_value='lcov:\n  Installed: (none)\n  Candidate: 2.0-1\n') as policy:
            self.assertEqual(environment.candidates(['lcov'], options), {'lcov': '2.0-1'})
        self.assertEqual(policy.call_args.args[0], ['apt-cache', *options, 'policy', 'lcov'])

    def test_candidates_batch_the_closure_and_keep_explicit_versions(self):
        policy = ('liblzma5:\n  Installed: 5.4-1\n  Candidate: 5.6-1\n'
                  'libudev1:amd64:\n  Installed: 255-1\n  Candidate: 255-2\n')
        with patch.object(environment.subprocess, 'check_output', return_value=policy) as query:
            self.assertEqual(environment.candidates(
                ['zlib1g=1.3-2', 'libudev1:amd64', 'liblzma5'], []),
                {'zlib1g': '1.3-2', 'libudev1:amd64': '255-2', 'liblzma5': '5.6-1'})
        query.assert_called_once()
        self.assertEqual(query.call_args.args[0],
                         ['apt-cache', 'policy', 'liblzma5', 'libudev1:amd64'])
        # APT omits the native architecture suffix in policy headings.
        with patch.object(environment.subprocess, 'check_output',
                          return_value='libudev1:\n  Candidate: 255-2\n'):
            self.assertEqual(environment.candidates(['libudev1:amd64'], []),
                             {'libudev1:amd64': '255-2'})
        for policy in ['liblzma5:\n  Candidate: (none)\n', '']:
            with patch.object(environment.subprocess, 'check_output', return_value=policy):
                with self.assertRaisesRegex(ValueError, 'No APT candidate'):
                    environment.candidates(['liblzma5'], [])

    def test_download_fallback_keeps_the_same_exact_versions_and_installs_offline(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'apt', side_effect=[subprocess.CalledProcessError(124, 'timeout'),
                                                             None, None, None]) as apt:
            root = Path(tmp)
            (root / 'plan.json').write_text(json.dumps({'source_index': 0, 'versions': {'libdep': '1:2.0-1'}}))
            environment.install(root / 'cache', root)
            commands = [c.args[0] for c in apt.call_args_list]
            self.assertEqual(commands[0], commands[2])
            self.assertEqual(commands[1], ['update'])
            self.assertIn('libdep=1:2.0-1', commands[0])
            self.assertIn('--download-only', commands[0])
            self.assertIn('--no-download', commands[3])
            self.retry_sleep.assert_called_once()
            self.assertTrue(all('--no-remove' in command for command in commands if command != ['update']))

    def test_configuration_failure_is_not_retried_as_a_mirror_problem(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'apt', side_effect=[None, subprocess.CalledProcessError(100, 'dpkg')]) as apt:
            root = Path(tmp)
            (root / 'plan.json').write_text(json.dumps({'source_index': 0, 'versions': {'lcov': '1'}}))
            with self.assertRaises(subprocess.CalledProcessError):
                environment.install(root / 'cache', root)
            self.assertEqual(apt.call_count, 2)
            self.retry_sleep.assert_not_called()

    def test_bundle_producer_downloads_pins_even_when_already_installed(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.dict(os.environ, RODIN_APT_SNAPSHOT='shared'), \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'apt') as apt, \
                patch.object(environment, 'export_bundle') as export:
            root = Path(tmp)
            plan = {'source_index': 0, 'requested': ['lcov'], 'versions': {'lcov': '1'}}
            (root / 'plan.json').write_text(json.dumps(plan))
            environment.install(root / 'cache', root, root / 'bundle')
            download, install = [call.args[0] for call in apt.call_args_list]
            self.assertIn('--reinstall', download)
            self.assertIn('--download-only', download)
            self.assertIn('lcov=1', download)
            self.assertIn('lcov=1', install)
            self.assertIn('--no-download', install)
            export.assert_called_once_with(root / 'bundle', root / 'cache', plan)

    def test_bundle_installs_only_exact_archives_and_checks_them_before_apt(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment.subprocess, 'check_output') as probe, \
                patch.object(environment, 'apt') as apt:
            root = Path(tmp)
            cache = root / 'cache'
            bundle = root / 'bundle'
            cache.mkdir()
            filenames = ['libdep_2_arm64.deb', 'libdep_2_amd64.deb', 'libdep_3_amd64.deb', 'lcov_1_all.deb']
            for filename in filenames:
                (cache / filename).write_text(filename)
            probe.side_effect = lambda command, **_: ('amd64' if command[0] == 'dpkg' else
                                                       '\t'.join(Path(command[-1]).stem.split('_')))
            plan = {'requested': ['lcov'], 'versions': {'lcov': '1', 'libdep:amd64': '2'},
                    'snapshot': environment.SHARED_APT_SNAPSHOT}
            environment.export_bundle(bundle, cache, plan)
            self.assertEqual(sorted(path.name for path in bundle.iterdir()),
                             ['lcov_1_all.deb', 'libdep_2_amd64.deb', 'manifest.json'])

            def check_offline_options(arguments, options, _archives, _timeout):
                self.assertEqual(arguments, ['--yes', '--no-remove', '--allow-downgrades', 'install',
                                 str((bundle / 'lcov_1_all.deb').resolve()),
                                 str((bundle / 'libdep_2_amd64.deb').resolve())])
                overrides = dict(option.split('=', 1) for option in options if option != '-o')
                self.assertEqual(set(overrides), {'Dir::Etc::sourcelist', 'Dir::Etc::sourceparts',
                                                 'Dir::State::lists'})
                for value in overrides.values():
                    path = Path(value)
                    self.assertFalse(list(path.iterdir()) if path.is_dir() else path.read_text())

            apt.side_effect = check_offline_options
            environment.install_bundle(bundle, ['lcov'], root / 'install-cache', snapshot_only=True)
            manifest_path = bundle / 'manifest.json'
            manifest = json.loads(manifest_path.read_text())
            manifest['snapshot'] = None
            manifest_path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, 'does not match'):
                environment.install_bundle(bundle, ['lcov'], root / 'install-cache', snapshot_only=True)
            (bundle / 'libdep_2_amd64.deb').write_text('changed archive')
            with self.assertRaisesRegex(ValueError, 'checksum or file mismatch'):
                environment.install_bundle(bundle, ['lcov'], root / 'install-cache')
            apt.assert_called_once()

    def test_bundle_consumer_uses_exact_artifact_name_and_installs_before_compiler_selection(self):
        action = yaml.safe_load((ROOT / '.github/actions/apt-bundle/action.yml').read_text())
        steps = action['runs']['steps']
        upload = next(s for s in steps if s.get('uses') == './.github/actions/upload-artifacts')
        download = next(s for s in steps if s.get('uses') == './.github/actions/download-artifacts')
        self.assertEqual(json.loads(download['with']['names']), [upload['with']['name']])
        self.assertEqual(download['with']['path'] + '/', upload['with']['path'])
        self.assertEqual(download['with']['merge-single'], True)
        self.assertEqual(upload['if'], "inputs.publish == 'true'")
        self.assertEqual(download['if'], "inputs.publish != 'true'")
        offline = next(s for s in steps if s.get('name') == 'Install pinned packages offline')
        self.assertLess(steps.index(download), steps.index(offline))
        restore = next(s for s in steps if s.get('uses') == 'actions/cache/restore@v5')
        save = next(s for s in steps if s.get('uses') == 'actions/cache/save@v5')
        self.assertEqual(restore['with'], save['with'])
        self.assertEqual(save['if'], "steps.provision.outputs.snapshot == 'true'")

    def test_snapshot_transport_failure_resolves_a_fresh_live_plan_but_never_caches_it(self):
        for failed_stage in ['indexes', 'archives']:
            with self.subTest(stage=failed_stage), tempfile.TemporaryDirectory() as tmp, \
                    patch.object(environment, 'prepare') as prepare, \
                    patch.object(environment, 'install') as install:
                root = Path(tmp)
                error = environment.PackageSourceUnavailable(failed_stage)
                if failed_stage == 'indexes':
                    prepare.side_effect = [error, None]
                else:
                    install.side_effect = [error, None]
                output = root / 'output'
                with patch.dict(os.environ, GITHUB_OUTPUT=str(output)):
                    environment.provision_bundle(['lcov'], root, root / 'bundle')
                self.assertFalse(output.exists())
                first, second = prepare.call_args_list
                self.assertEqual(first.kwargs, {'mirrors': environment.MIRRORS[:1],
                                                'snapshot': environment.SHARED_APT_SNAPSHOT, 'for_bundle': True})
                self.assertEqual(second.kwargs, {'snapshot': '', 'for_bundle': True})
                self.assertNotEqual(first.args[2], second.args[2])
                self.assertEqual(install.call_args.args[-1], root / 'bundle')
                self.assertEqual(install.call_args.kwargs, {'snapshot': ''})

    def test_package_configuration_failure_does_not_change_source(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(environment, 'prepare') as prepare, \
                patch.object(environment, 'install', side_effect=subprocess.CalledProcessError(1, 'dpkg')):
            root = Path(tmp)
            with self.assertRaises(subprocess.CalledProcessError):
                environment.provision_bundle(['lcov'], root, root / 'bundle')
            prepare.assert_called_once()

    def test_slow_snapshot_download_has_a_bounded_larger_budget(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=['-o', 'APT::Snapshot=' + environment.SHARED_APT_SNAPSHOT]), \
                patch.object(environment, 'apt') as apt:
            root = Path(tmp)
            (root / 'plan.json').write_text(json.dumps({'source_index': 0, 'versions': {'petsc-dev': '1'}}))

            def transfer(arguments, options, cache, timeout):
                if '--download-only' in arguments and timeout < 540:
                    raise subprocess.CalledProcessError(124, 'timeout')

            apt.side_effect = transfer
            environment.install(root / 'cache', root)
            self.assertEqual(apt.call_count, 2)
            download, install = apt.call_args_list
            self.assertEqual(download.args[3], 900)
            self.assertIn('petsc-dev=1', download.args[0])
            self.assertIn('--no-download', install.args[0])

    def test_all_download_sources_failing_fails_the_job(self):
        with tempfile.TemporaryDirectory() as tmp, \
                patch.object(environment, 'sources', return_value=[]), \
                patch.object(environment, 'apt', side_effect=subprocess.CalledProcessError(100, 'apt')):
            root = Path(tmp)
            (root / 'plan.json').write_text(json.dumps({'source_index': 0, 'versions': {'lcov': '1'}}))
            with self.assertRaisesRegex(RuntimeError, 'All APT archive sources failed'):
                environment.install(root / 'cache', root)

    def test_cache_contains_only_archives_and_uses_resolved_version_key(self):
        action = yaml.safe_load((ROOT / '.github/actions/apt-dependencies/action.yml').read_text())
        steps = action['runs']['steps']
        restore = next(s for s in steps if s.get('uses') == 'actions/cache/restore@v5')
        save = next(s for s in steps if s.get('uses') == 'actions/cache/save@v5')
        self.assertEqual(restore['with']['path'], '${{ runner.temp }}/rodin-apt-archives/*.deb')
        self.assertEqual(restore['with']['key'], '${{ steps.plan.outputs.key }}')
        self.assertEqual(restore['with'], {**save['with'], 'restore-keys': '${{ steps.plan.outputs.restore-prefix }}'})
        self.assertLess(next(i for i, s in enumerate(steps) if s.get('id') == 'plan'), steps.index(restore))
        self.assertLess(next(i for i, s in enumerate(steps) if s.get('name') == 'Install resolved dependencies'),
                        steps.index(save))

    def test_hierarchy_and_execution_no_longer_delete_all_tools_unconditionally(self):
        for path in ['TestDirectoryBuild.yml', 'TestGroup.yml']:
            text = (ROOT / '.github/workflows' / path).read_text()
            self.assertNotIn('sudo rm -rf', text)
            self.assertNotIn('apt-get clean', text)
            self.assertIn('python3 dev/ci_environment.py disk', text)

    def test_every_compiler_setup_is_preceded_by_the_source_guard(self):
        count = 0
        paths = list((ROOT / '.github/workflows').glob('*.yml'))
        paths += list((ROOT / '.github/actions').glob('*/action.yml'))
        for path in paths:
            document = yaml.safe_load(path.read_text())
            groups = [job.get('steps', []) for job in document.get('jobs', {}).values()]
            groups.append(document.get('runs', {}).get('steps', []))
            for steps in groups:
                for i, step in enumerate(steps):
                    if step.get('uses', '').startswith('aminya/setup-cpp@'):
                        count += 1
                        self.assertGreater(i, 0, str(path))
                        self.assertEqual(steps[i - 1].get('uses'), './.github/actions/prepare-apt', str(path))
        self.assertGreater(count, 0)

    def test_unused_microsoft_feed_is_removed_without_changing_ubuntu_or_comments(self):
        ubuntu = 'deb [signed-by=/keys/ubuntu.gpg] https://archive.ubuntu.com/ubuntu noble main\n'
        microsoft = 'deb [signed-by=/keys/microsoft.gpg] https://packages.microsoft.com/ubuntu/24.04/prod noble main\n'
        comment = '# https://packages.microsoft.com/ubuntu/24.04/prod\n'
        self.assertEqual(environment.without_microsoft_ubuntu(ubuntu + microsoft + comment), ubuntu + comment)
        self.assertEqual(environment.without_microsoft_ubuntu(ubuntu), ubuntu)
        self.assertEqual(environment.without_microsoft_ubuntu(comment), comment)

    def test_deb822_filters_only_microsoft_uris_and_preserves_signature_fields(self):
        vendor = 'Types: deb\nURIs: https://packages.microsoft.com/ubuntu/24.04/prod\nSuites: noble\nSigned-By: /keys/vendor.gpg\n'
        ubuntu = 'Types: deb\nURIs: https://archive.ubuntu.com/ubuntu\nSuites: noble\nSigned-By: /keys/ubuntu.gpg\n'
        self.assertEqual(environment.without_microsoft_ubuntu(vendor + '\n' + ubuntu, True), ubuntu)
        mixed = ubuntu.replace('URIs: ', 'URIs: https://packages.microsoft.com/ubuntu/24.04/prod ')
        self.assertEqual(environment.without_microsoft_ubuntu(mixed, True), ubuntu)
        self.assertEqual(environment.without_microsoft_ubuntu(ubuntu + '\n\n', True), ubuntu + '\n\n')
        self.assertEqual(environment.without_microsoft_ubuntu(vendor, True), '')

    def test_source_setup_leaves_local_and_self_hosted_systems_untouched(self):
        with patch.dict(os.environ, GITHUB_ACTIONS='true', RUNNER_ENVIRONMENT='self-hosted'), \
                patch.object(environment.subprocess, 'run') as run:
            environment.setup_sources()
            run.assert_not_called()

    def test_hosted_source_setup_backs_up_then_installs_only_filtered_definition(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'sources.list.d').mkdir()
            source = root / 'sources.list.d/microsoft-prod.list'
            source.write_text('deb https://packages.microsoft.com/ubuntu/24.04/prod noble main\n')
            commands = []
            def execute(command, **kwargs):
                commands.append(command)
                if command[1] == 'install':
                    self.assertEqual(Path(command[-2]).read_text(), '')
            with patch.dict(os.environ, GITHUB_ACTIONS='true', RUNNER_ENVIRONMENT='github-hosted'), \
                    patch.object(environment.subprocess, 'run', side_effect=execute):
                environment.setup_sources(root)
            self.assertEqual(commands[0], ['sudo', 'cp', '--', str(source), str(source) + '.rodin-backup'])
            self.assertEqual(commands[1][:4], ['sudo', 'install', '-m', '644'])



if __name__ == '__main__':
    unittest.main()
