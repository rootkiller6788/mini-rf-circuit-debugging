import os
def w(path, content):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        f.write(content)
    print(f'{path}: {len(content.splitlines())} lines')

# match_math.h content
content = open('include/match_math.h.template', 'r').read() if False else 'test'
print('test ok')