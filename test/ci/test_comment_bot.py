import copy
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/ci"))
from comment_bot import Bot, PROJECT, matches, parse_command


class FakeAPI:
    def __init__(self, text):
        self.text = text
        self.access = 30
        self.mr = {
            "state": "opened",
            "source_project_id": PROJECT,
            "target_project_id": PROJECT,
            "sha": "abc123",
            "source_branch": "feature",
        }
        self.jobs = [
            {
                "id": 9,
                "name": "lcg_cuda: [gcc13, AVX, vc, Release]",
                "status": "success",
                "ref": "feature",
                "commit": {"id": "abc123"},
            }
        ]
        self.posts = []
        self.fail_post = False

    def request(self, method, path, data=None, raw=False):
        if method == "POST":
            self.posts.append((path, data))
            if self.fail_post:
                raise RuntimeError("transport failed after reservation")
            return {"sha": "abc123", "web_url": "https://gitlab.cern.ch/example"}
        if "/notes/" in path:
            return {"body": self.text, "author": {"id": 42}}
        if path.startswith("members/"):
            return {"access_level": self.access}
        if path == "merge_requests/7":
            return self.mr
        if path.startswith("repository/"):
            return 'variables:\n  VECGEOM_CI_CONTROL_VERSION: "1"\n'
        if path.startswith("pipelines?"):
            return [{"id": 8}]
        if path.startswith("pipelines/8/jobs?"):
            return self.jobs
        if path.startswith("jobs/"):
            return self.jobs[0]
        raise AssertionError(path)


def payload(text):
    return {
        "object_kind": "note",
        "project": {"id": PROJECT},
        "merge_request": {"iid": 7},
        "object_attributes": {
            "id": 11,
            "noteable_type": "MergeRequest",
            "note": text,
            "action": "create",
        },
    }


class CommandTests(unittest.TestCase):
    def setUp(self):
        self.text = (
            "/ci run lcg_cuda compiler=gcc13 backend=vc build=Release option=AVX"
        )
        self.api = FakeAPI(self.text)
        self.bot = Bot(self.api, ":memory:")
        self.addCleanup(self.bot.db.close)

    def test_start_selected_configuration(self):
        result = self.bot.handle(payload(self.text))
        self.assertEqual(result["state"], "started")
        path, data = self.api.posts[0]
        self.assertEqual(path, "pipeline")
        self.assertEqual(data["ref"], "feature")
        values = {v["key"]: v["value"] for v in data["variables"]}
        self.assertEqual(values["VECGEOM_CI_GROUP"], "lcg_cuda")
        self.assertEqual(values["VECGEOM_CI_BACKEND"], "vc")
        self.assertEqual(values["VECGEOM_CI_BUILD_TYPE"], "Release")
        self.assertEqual(values["VECGEOM_LCG_CI"], "full")

    def test_redelivery_starts_only_once(self):
        first = self.bot.handle(payload(self.text))
        self.assertEqual(self.bot.handle(payload(self.text)), first)
        self.assertEqual(len(self.api.posts), 1)

    def test_uncertain_failure_is_not_reexecuted(self):
        self.api.fail_post = True
        with self.assertRaises(RuntimeError):
            self.bot.handle(payload(self.text))
        result = self.bot.handle(payload(self.text))
        self.assertEqual(result["state"], "error")
        self.assertEqual(len(self.api.posts), 1)

    def test_developer_access_required(self):
        self.api.access = 20
        with self.assertRaisesRegex(ValueError, "Developer"):
            self.bot.handle(payload(self.text))
        self.assertEqual(self.api.posts, [])

    def test_live_comment_is_authoritative(self):
        event = payload(self.text)
        event["object_attributes"]["note"] = "/ci run all"
        with self.assertRaisesRegex(ValueError, "changed"):
            self.bot.handle(event)
        self.assertEqual(self.api.posts, [])

    def test_fork_mr_rejected(self):
        self.api.mr["source_project_id"] = 123
        with self.assertRaisesRegex(ValueError, "same-project"):
            self.bot.handle(payload(self.text))
        self.assertEqual(self.api.posts, [])

    def test_other_project_rejected(self):
        event = payload(self.text)
        event["project"]["id"] = 123
        with self.assertRaisesRegex(ValueError, "scoped"):
            self.bot.handle(event)

    def test_edited_comment_ignored(self):
        event = payload(self.text)
        event["object_attributes"]["action"] = "update"
        self.assertIn("ignored", self.bot.handle(event))
        self.assertEqual(self.api.posts, [])

    def test_retry_job_id(self):
        result = self.bot.execute(self.api.mr, parse_command("/ci retry 9"))
        self.assertEqual(result["state"], "retried")
        self.assertEqual(self.api.posts[0][0], "jobs/9/retry")

    def test_retry_old_revision_rejected(self):
        self.api.jobs[0]["commit"]["id"] = "old"
        with self.assertRaisesRegex(ValueError, "current head"):
            self.bot.execute(self.api.mr, parse_command("/ci retry 9"))
        self.assertEqual(self.api.posts, [])

    def test_other_branch_same_sha_rejected(self):
        self.api.jobs[0]["ref"] = "master"
        with self.assertRaisesRegex(ValueError, "source branch"):
            self.bot.execute(self.api.mr, parse_command("/ci retry 9"))
        self.assertEqual(self.api.posts, [])

    def test_duplicate_state_survives_restart(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "commands.sqlite3"
            first = Bot(self.api, path)
            result = first.handle(payload(self.text))
            first.db.close()
            second = Bot(self.api, path)
            try:
                self.assertEqual(second.handle(payload(self.text)), result)
            finally:
                second.db.close()
        self.assertEqual(len(self.api.posts), 1)

    def test_retry_validates_all_jobs_before_mutation(self):
        other = copy.deepcopy(self.api.jobs[0])
        other.update(id=10, status="running")
        self.api.jobs.append(other)
        with self.assertRaisesRegex(ValueError, "finished"):
            self.bot.execute(self.api.mr, parse_command("/ci retry lcg_cuda"))
        self.assertEqual(self.api.posts, [])

    def test_gcc14_job_selection(self):
        job = {
            "name": "lcg_cpu: [gcc14, LCG_110a, x86_64-el9-gcc14-opt, AVX, vc, Debug]"
        }
        self.assertTrue(
            matches(job, "lcg_cpu", {"compiler": "gcc14", "build": "Debug"})
        )
        self.assertFalse(matches(job, "lcg_cpu", {"build": "Release"}))

    def test_alice_configuration_selection(self):
        command = parse_command("/ci run alice config=NOSURF_NAVINDEX_ROOT")
        self.assertEqual(command[1], "ALICE")
        self.assertTrue(
            matches(
                {
                    "name": "ALICE: [NOSURF_NAVINDEX_ROOT, Vc, OFF, index, OFF, OFF, OFF]"
                },
                command[1],
                command[2],
            )
        )

    def test_invalid_commands(self):
        for text in (
            "/ci run unknown",
            "/ci run lcg_cuda x=1",
            "/ci run 9",
            "/ci run all compiler=gcc13",
            "/ci run ALICE compiler=gcc13",
            "/ci run lcg_cuda config=NOSURF_NAVINDEX_ROOT",
            "/ci run lcg_cuda backend=vc backend=scalar",
        ):
            with self.subTest(text=text), self.assertRaises(ValueError):
                parse_command(text)

    def test_impossible_configuration_rejected(self):
        for text in (
            "/ci run lcg_cuda compiler=gcc14",
            "/ci run lcg_cuda option=GDML backend=vc",
            "/ci run lcg_cpu compiler=gcc16 option=default",
        ):
            with (
                self.subTest(text=text),
                self.assertRaisesRegex(ValueError, "existing matrix"),
            ):
                parse_command(text)

    def test_ordinary_comment_ignored(self):
        self.api.text = "Looks good"
        self.assertIn("ignored", self.bot.handle(payload(self.api.text)))
        self.assertEqual(self.api.posts, [])


if __name__ == "__main__":
    unittest.main()
