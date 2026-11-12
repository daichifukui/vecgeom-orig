FROM registry.cern.ch/docker.io/python:3.12-slim
RUN useradd --uid 10001 --create-home ci-bot && mkdir /data && chown ci-bot:ci-bot /data
WORKDIR /app
COPY scripts/ci/comment_bot.py /app/comment_bot.py
USER ci-bot
EXPOSE 8080
CMD ["python3", "-u", "/app/comment_bot.py"]
