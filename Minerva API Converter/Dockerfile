FROM python:3.11-slim

WORKDIR /app

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY minerva_conv.py .

RUN mkdir -p input output

CMD ["python", "minerva_conv.py", "--batch", "input", "--output", "output"]
