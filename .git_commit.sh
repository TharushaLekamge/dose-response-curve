#!/usr/bin/env bash
# usage: .git_commit.sh "message"   (generic local identity; attribution trailers appended)
git add -A && git -c user.name=analyst -c user.email=analyst@localhost commit -q -m "$1

Co-Authored-By: Claude Sonnet 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01Fi2AnCgV9CmtYJi5rBjagv" && git log --oneline | head -1
